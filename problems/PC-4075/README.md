# PC-4075 · A convergent four-phonon coefficient at logarithmic quintic curvature

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004075/) · Partial result. I evaluate the on-shell four-phonon exchange integral in a specified small-curvature model. Identifying this term with the actual coherent decay would require additional dynamical control.

[Castin, Table 1 and footnote 49](https://comptes-rendus.academie-sciences.fr/physique/item/10.5802/crphys.244.pdf#page=52) sets aside logarithms in the power count. [Kurkjian, Castin and Sinatra, Eqs. (129)–(140)](https://arxiv.org/pdf/1611.01954#page=21) treat the concave case at fixed cubic curvature. The [phonon number relaxation problem](https://arxiv.org/abs/2604.18298) has a different observable. Here the logarithm fixes the small angular scale even when the cubic coefficient changes sign. The proof below handles the soft and nearly equal-momentum regions of the integral without a collinear cutoff.

## Precisely specified term

Put $\tau=k_BT/(mc^2)$, $\xi=\hbar/(mc)$, and measure wave numbers in $\tau/\xi$ and phonon energies in $k_BT$. Assume the dimensionless dispersion on the low-energy band is

$$
e(v)=v+\tau^4\{g_\tau v^3 + b_\tau v^5 - a v^5\log[1/(\tau v)]\},\qquad
a>0,\quad |g_\tau|+|b_\tau|\le C .
$$

Here $g_\tau=\gamma/(8\tau^2)$ so this includes $\gamma=0$. The **sign and nonvanishing** of the logarithm are assumptions. Use external magnitudes $\tau v\le k_0$ with $k_0$ fixed sufficiently small and the same dispersion up to $2k_0$. Fix incoming magnitude $x>0$, integrate over $\mathbf y,\mathbf z$ in three dimensions, set $\mathbf w=\mathbf x+\mathbf y-\mathbf z$, and denote magnitudes by the corresponding plain letters. Write

$$
p=|\mathbf x+\mathbf y|,\quad l_v=|\mathbf x-\mathbf v|,\quad
S_\tau=\frac{p}{2(e(x)+e(y)-e(p))},\quad
T_{\tau,v}=\frac{l_v}{2(e(l_v)-|e(x)-e(v)|)} .
$$

For a dimensionless vertex coefficient $G\ne0$ consider the normalized on-shell rate term

$$
\begin{aligned}
\mathcal R_\tau
&=\tau^5\int d^3y\,d^3z\,
\delta(e(x)+e(y)-e(z)-e(w))\,W_\tau\,|\mathcal A_\tau|^2,\\
\mathcal A_\tau
&=\tau^2\sqrt{xyzw}\,[G(S_\tau-T_{\tau,z}-T_{\tau,w})+B_\tau],\\
W_\tau
&=(1-e^{-e(x)}) n(y)(1+n(z))(1+n(w)),\qquad
n(v)=(e^{e(v)}-1)^{-1}.
\end{aligned}
$$

Here $B_\tau$ may be any uniformly bounded background. This defines a pole model with a common collinear residue. In the units of Eq. (129) restore $mc^2/[4\pi^5\hbar(\rho\xi^3)^2]$ in front, with $\rho$ particle density. The bracket in the thermal weight follows from detailed balance. The normalization of the three poles can be checked by replacing the dispersion correction by $-d v^3/8$ and scaling the mutual angles by $\sqrt d$. For example $d S_\tau$ then tends to $1/[xy(\theta^2/(x+y)^2+3/4)]$ for mutual angle $\sqrt d\,\theta$, as in Eq. (134). This is a check on the convention, not a derivation of the exact in-medium vertex.

## Limit

Put $d=a\tau^4\log(1/\tau)$. Then

$$
\mathcal R_\tau\sim\frac{2\pi |G|^2 \tau^5}{a\log(1/\tau)}\, I(x)
$$

with the following finite, strictly positive coefficient. For $y>0$, $0<z<s=x+y$, use $w_0=s-z$, $\nu=z^5+w_0^5-x^5-y^5$ and $u>\max(0,-\nu)$. Define planar vectors $A,B$ making angle $\phi$ and having lengths

$$
|A|=\sqrt{2xyu/s},\qquad |B|=\sqrt{2zw_0(u+\nu)/s}.
$$

Put $B_z=B$, $B_{w_0}=-B$, $r_v=|x-v|$ and

$$
\begin{aligned}
S&=\frac{s}{2(u+s^5-x^5-y^5)},\\
T_v&=\frac{r_v}{2\left[
\frac{xv}{2r_v}|A/x-B_v/v|^2
+\max(x,v)^5-\min(x,v)^5-r_v^5\right]},\\
I(x)&=\int_0^\infty dy\int_0^s dz\int_{\max(0,-\nu)}^\infty du
\int_0^{2\pi}d\phi\,
(yzw_0)^2 W_0\, (S-T_z-T_{w_0})^2 .
\end{aligned}
$$

Use $e(v)=v$ in $W_0$, with $w=w_0$. Labels for the two outgoing legs distinguish the two vectors even when their magnitudes coincide. Values at $r_v=0$ are immaterial. On any interior open set avoiding these coincidences, $T_z+T_{w_0}$ is strictly convex in $\cos\phi$ as the sum of reciprocals of positive affine functions with nonzero slopes and positive numerators. It cannot equal the constant $S$ for all angles. This proves positivity once convergence is established.

## Derivation and integrability

The energy constraint determines $w$ by inversion, since $1/2<e'<2$ for small enough band. If no allowed root exists take the integrand zero. The exact measure after eliminating the delta function is

$$
\frac{2\pi}{x}\frac{yzw}{e'(w)}\,dy\,dz\,dp\,d\phi,
\qquad
p\in[|x-y|,x+y]\cap[|z-w|,z+w].
$$

Indeed use $p$ for the incoming polar angle and $w$ for the polar angle of $\mathbf z$ around the total momentum. The remaining azimuth is that of the two transverse components. On compact interior sets $e(v)=v-d v^5+o(d)$, $w=w_0+d\nu+o(d)$. Write $p=s-du$. The triangle inequalities give the stated lower limit of $u$, and elementary triangle geometry gives the transverse components of $\mathbf x,\mathbf z$ relative to the total direction as $\sqrt d\,A,\sqrt d\,B$ to leading order. Consequently

$$
l_v-|x-v|=\frac{d x v}{2|x-v|}|A/x-B_v/v|^2+o(d)
$$

away from equal magnitudes, using the **actual** $w$ in the subtracted absolute difference. Thus the three poles multiplied by $d$ converge to $S,T_z,T_{w_0}$. One power of $d$ comes back from $dp$, giving $\tau^9/d$.

To justify this limit, constants below may depend on fixed $x$. Uniformly for $h,k>0$ with $h+k\ge x$ and $\tau(h+k)\le2k_0$,

$$
e(h)+e(k)-e(h+k)\ge c_x d h k.
$$

Indeed the second derivative of $v^5\log[1/(\tau v)]$ is $v^3(20\log[1/(\tau v)]-9)$. Integrate over the rectangle $[0,h]\times[0,k]$ at the sum of its arguments. Taking the upper half of each interval gives a positive contribution of order $hk(h+k)^3\log[1/(\tau(h+k))]$. The bounded quintic coefficient can be absorbed by choosing $k_0$ small. The cubic term costs at most $3|g_\tau|hk(h+k)$ before multiplying by $\tau^4$, negligible uniformly as $(h+k)^2\log[1/(\tau(h+k))]$ is increasing in the band and diverges at $h+k=x$. This estimate uses only splittings with total magnitude at least $x$, so no assumption of global concavity at arbitrarily soft momenta is needed.

For the sum pole it follows that

$$
d\int S_\tau^2\,dp\le C_x(1+y)^2/y
$$

by integrating the inverse square of $s-p+c_x d xy$, adjusting constants via $e'\ge1/2$. For the difference pole with leg $z$, use $l_z$ instead of $p$ and take the remaining azimuth around the transfer direction. The **same measure factor** follows by first integrating the polar angle of $\mathbf z$ about $\mathbf x$, then that of $\mathbf y$ around $\mathbf x-\mathbf z$. At $r=|x-z|$ the splitting is of the larger of $x,z$ into $\min(x,z)$ and $r$. Thus for $l_z\ge r$,

$$
T_{\tau,z}\le C_x\left(1+\frac{r}{l_z-r+c_x d r\min(x,z)}\right),
\qquad
d\int T_{\tau,z}^2\,dl_z\le C_x\left(d(x+z)+\frac r{\min(x,z)}\right).
$$

The coincidence $r=0$ follows directly from $e(l)\ge l/2$. Interchanging outgoing variables gives the identical estimate with $w$, and $|dw/dz|$ stays bounded above and below. The azimuthal integrals add only a factor $2\pi$ in these separate bounds. All remaining weights $(yzw)^2 W_\tau/e'(w)$ are bounded by $C_x yzw (1+y)^m e^{-y/2}$ for a fixed power $m$, since $z,w\le4(x+y)$. Hence the factors $1/y,1/z,1/w$ are harmless. The bounded background contributes $O(d)$ after normalization. By the sum-of-squares bound, large $y$ and small neighborhoods of the soft and equal-magnitude surfaces can be discarded with uniformly small error.

Finally on the remaining compact magnitude set, large $u$ tails of the sum pole cost $O(1/u_{\min})$. For each difference pole the transfer estimate also gives an $O(1/H)+O(d)$ bound outside $l_v-r_v\le Hd$ for any fixed large $H$. Inside this strip the angle between $\mathbf x$ and $\mathbf v$ is $O_H(\sqrt d)$ by the cosine law. The other two legs have magnitudes differing by $r_v+O(d)$ by energy conservation and their vector difference has the same length $l_v$. Their angle is therefore also $O_H(\sqrt d)$. The two difference vectors agree up to sign, with longitudinal ordering fixed by the energy equation. As $r_v$ is bounded away from zero, both pairs point along the same direction up to $O_H(\sqrt d)$. Thus $s-p=O_H(d)$ and $u$ is bounded on that strip. This proves tightness in the sum coordinates. On bounded $u$ away from the exceptional surfaces the scaled poles are uniformly bounded, so dominated convergence finishes the proof.

## What this does and does not predict

The on-shell term has ratio $O(1/\log^2(1/\tau))$ to the typical collinear detuning $\tau d$ in units of $mc^2$. This separation is absent in a count retaining only powers of temperature. It does not establish that the Markov approximation holds. The logarithmic coefficient and finite-temperature dispersion, off-shell self-energy over the decay window and higher collision orders must be controlled before inferring a first $1/e$ time. No such inference is made here.

Run `python -I -B -X utf8 check.py` for the [finite checks](check_output.txt) of the angular limits, interference and normalizations.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, mpmath 1.3.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
