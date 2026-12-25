# Fixed-volume scarness can vanish in law and diverge in mean

Partial result for [PC-4573](https://openrsi.foundation/openrsi-physics/commons/p/PC-004573/). Use $N=8$, the full continuous family of interaction-suppressing (IS) orbits, and the lowest $10\%$ by absolute energy in the zero-momentum, even-reflection sector. The spin $s$ tends to infinity through integers or half-integers. Use natural logarithms.

**Results.** The empirical distribution of the specified scarness in that central fraction converges weakly to a point mass at zero, for any choice of eigenbasis in the sector. In contrast, its mean satisfies

$$
\liminf_{s\to\infty}\frac{\operatorname{mean}_{\rm central} S}{\log s}
\ \ge\ \frac{10}{\sqrt{2\pi e}} .
$$

The complex Haar comparison converges in distribution to the supremum of radial averages of a planar Gaussian intensity, specified below. Its mean remains bounded and converges, and the limit is at least one almost surely. In particular the fraction of central eigenstates exceeding the $90$th percentile of Haar tends to zero. These statements concern the normalization and energy window in the question. **The infinite-time return contrast remains open here.** A large mean scarness alone need not imply dynamical memory.

## 1. The projected kernel

Write $b=(2.4,0,0.4)$, $B=|b|$, $F=b\cdot\sum_j\mathbf S_j$, $V=-(1.8/s)\sum_j S_j^z S_{j+1}^z$, $H=F+V$. Let $u(n)$ be the coherent product along $++--++--$ with positive spins pointing along $n$. Its orbit is the circle of fixed polar angle $\theta$ about $b$, traversed with uniform azimuth $\phi$. Angles $0,\pi$ are included by continuity. Use the dihedral average $P$, the projector on the sector of dimension $D$. Put $w(n)=2Pu(n)$. For a normalized sector vector $\psi$, the scarness of [Pizzi et al., Eq. (S5)](https://arxiv.org/html/2408.10301v2) is exactly

$$
 S(\psi)=D\sup_\theta\int_0^{2\pi}|\langle w(n),\psi\rangle|^2\,\frac{d\phi}{2\pi}.
$$

Choose a spinor for $n$ and its time reverse for $-n$, raising each to the symmetric power $2s$. Phases cancel in the balanced product. Reflections of the sign pattern are translates, so $Pu$ is the average over four translates. For $x=n\cdot n'$,

$$
\langle w(n),w(n')\rangle
=K_s(x)=\left(\frac{1+x}2\right)^{8s}
+\left(\frac{1-x}2\right)^{8s}
+2\left(\frac{1-x^2}4\right)^{4s}.
\tag{1}
$$

The four overlaps are from shifts $0,2,1,3$ in that order. A sign-matched spinor pair has squared overlap $(1+x)/2$, an opposite pair has $(1-x)/2$. Conjugate factors pair up, and the sign on the crossed factors occurs to an even power. In particular $\|w\|=1$ and $w(-n)=w(n)$, so it suffices to take $0\le\theta\le\pi/2$.

## 2. Almost all the central eigenstates have small scarness

The sector empirical law of $H/s$ tends weakly to the law of the classical energy

$$
\sum_j b\cdot n_j-1.8\sum_j n_j^z n_{j+1}^z
$$

for eight independent uniform unit vectors. To check the moments, each site has a coherent-state resolution of normalized trace (rotation invariance and irreducibility). In a coherent product of $2s$ spinors the expectation of any fixed monomial of $\mathbf S/s$ converges to the corresponding monomial of $n$, since repeated spinor indices cost $O(1/s)$. Inserting a permutation into an unnormalized trace of a tensor product gives one trace of an ordered product per cycle. All scaled spin factors have norm at most one, so every nonidentity group element costs at least one power of $2s+1$ relative to the identity, both in each fixed moment and in $D$. Spectra are uniformly bounded after scaling. This proves the claim by polynomial approximation. The limit has no atoms, since conditioning on all but one vector leaves a linear functional with nonzero $x$ coefficient. In particular all levels with $|E|=o(s)$ lie in the selected fraction eventually.

Uniformly in $n$,

$$
\|H^2 w(n)\|^2=O(s^2).
\tag{2}
$$

Indeed put $\sigma_j=\pm1$ for the pattern and $\mathbf d_j=\mathbf S_j-s\sigma_j n$. In the expansion of $H$ the constant vanishes, and both linear interaction terms vanish after summation because $\sigma_{j-1}+\sigma_{j+1}=0$. On states within $k$ lowering operations in the individual coherent frames, any component of $\mathbf d_j$ costs at most $C_k\sqrt s$ in norm and raises the excitation cutoff by at most one. This follows from the spin ladder coefficients. Thus one action of $H$ costs $O_k(\sqrt s)$ while increasing the cutoff by at most two. Apply twice from $k=0$ and use $[P,H]=0$.

For an eigenvector $a$ write $h_a(\theta)$ for the azimuthal average in the definition of $S$, without $D$. It is a nonnegative trigonometric polynomial of degree at most $16s$ since each spinor projector is linear in $n$, and there are $16s$ copies. Its maximum is at most $(32s+1)$ times its mean over the full polar circle, since each Fourier coefficient is bounded by that mean. For fixed $\delta>0$, (2) and the spectral theorem consequently give

$$
\sum_{|E_a|\ge\delta s}\sup_\theta h_a(\theta)
\le (32s+1)\frac{O(s^2)}{(\delta s)^4}=O_\delta(s^{-1}).
$$

Thus the fraction of central levels with $S>\epsilon$ and $|E|\ge\delta s$ vanishes for each $\epsilon>0$. The remaining fraction is bounded in the limit by ten times the classical probability of $|E_{\rm cl}|\le\delta$. Send $\delta$ to zero.

## 3. Energy shells force the mean to grow

There is a second, finer scale $W(\theta)=2B\sqrt{s}\sin\theta$. Under the spectral measure of $H$ in $w(n)$, **$E/W$ converges to a standard normal along every sequence with $W\to\infty$**, including shrinking tilts. To see this, for any IS orientation the expansion in Section 2 gives

$$
\|V u(n)\|\le (1.8/s)\,8(s/2)=7.2 .
$$

Here the two centered operators on a bond act on independent spins and their one-site variances are at most $s/2$. Under $F$, IS products rotate into IS products with no net phase in the chosen gauge. Hence Duhamel's inequality gives

$$
\|(e^{itH/W}-e^{itF/W})w(n)\|\le 14.4 |t|/W .
$$

The field characteristic function is (1) for $x=1-2\sin^2\theta\sin^2(Bt/(2W))$. The leading term tends to $e^{-t^2/2}$ and the other two vanish. This proves the assertion by the continuity theorem. The same convergence holds after azimuthal averaging. It is uniform over any family whose minimum $W$ diverges, by taking a putative bad sequence.

Fix $\lambda>1$ and use widths $W_j=(\log s)\lambda^j$, $j\ge0$, with $\lambda W_j\le2B\sqrt s$. For each width choose the angle giving that width. The corresponding orbit places weight tending uniformly to $p_\lambda=\Pr(1\le|Z|<\lambda)$, $Z$ standard normal, in the absolute-energy shell $[W_j,\lambda W_j)$. These shells are disjoint, are all central for large $s$, and number $(1/2+o(1))\log s/\log\lambda$. On each shell bound the maximum from below by using its own angle, then sum over the shells. Dividing by the size of the central fraction gives

$$
\liminf\frac{\operatorname{mean}_{\rm central} S}{\log s}
\ge\frac{5p_\lambda}{\log\lambda}.
$$

Let $\lambda\downarrow1$. This mechanism uses the optimization over a continuum of angles. A fixed angular grid need not display it.

## 4. The Haar limit

Let $G(x)$, $x\in\mathbb R^2$, be a continuous circular complex Gaussian field of mean zero and covariance $e^{-|x-y|^2/2}$, with zero pseudocovariance. Put $e_\phi=(\cos\phi,\sin\phi)$. For a complex Haar state in the whole sector the limit law is

$$
\mathcal S=\sup_{r\ge0}H_*(r),\qquad
H_*(r)=\int_0^{2\pi}|G(r e_\phi)|^2\,\frac{d\phi}{2\pi}.
$$

First replace the Haar vector times $\sqrt D$ by a standard complex Gaussian vector $g$ in the sector. The resulting field $\langle w(n),g\rangle$ has covariance (1). Its Gaussian scarness is the Haar statistic times the independent random variable $\|g\|^2/D$, of mean one and variance $1/D$. Set $r=2\sqrt s\,\theta$. On compact planar disks the kernel tends to the displayed Gaussian covariance by expanding (1). Increments have second moment at most the squared planar distance, since the sphere map at that scale is length contracting by $1/(2\sqrt s)$ and the covariance gives squared directional derivative $K_s'(1)=4s$. Higher Gaussian moments then give tightness on compacts by the continuity criterion. This proves convergence of maxima over bounded radii.

To control all other radii, write $H_s(r)$ for the Gaussian azimuthal average, $0\le r\le\pi\sqrt s$. Its mean is one. The circle covariance operator has norm at most $C/(1+r)$. Indeed, for angle difference $\alpha$, $x=\cos^2\theta+\sin^2\theta\cos\alpha$. The first term of (1) is at most $\exp(-8s\sin^2\theta\sin^2(\alpha/2))$, the second bounded likewise with cosine in place of sine (since $1+x\ge2\sin^2\theta\cos^2(\alpha/2)$). The last term is exponentially small. Integrating the absolute kernel gives the norm bound because $\sin\theta\ge2\theta/\pi$. Thus $H_s(r)$ is a weighted sum of independent mean-one exponentials with total weight one and largest weight at most $C/(1+r)$. For $a>1$,

$$
\Pr(H_s(r)>a)\le e^{-(1+r)(a-1-\log a)/C}.
$$

For weights $p_i$ of maximum $b_*$, use the moment generating function and $-\log(1-tp_i)\le-(p_i/b_*)\log(1-tb_*)$, taking $tb_*=1-1/a$. Also $E|H_s'(r)|^2\le 4$ by Cauchy–Schwarz over the orbit, since the Gaussian amplitude and its radial derivative at each point are independent of variances one.

On the remaining interval from $R$ to the last radius, the expected positive excess of the supremum above $a$ is at most

$$
E(H_s(R)-a)_+
+2\int_R^\infty e^{-(1+r)(a-1-\log a)/(2C)}\,dr.
$$

This follows by integrating the derivative of the positive part and applying Cauchy–Schwarz. The same estimate passes to the limit first on compact intervals, then by monotone convergence. It vanishes for fixed $a>1$ as $R\to\infty$, and for $R=0$ as $a\to\infty$ (the first term is controlled by integrating the same tail). Finally $H_*(r)$ tends to one in mean square as $r\to\infty$ by the circle covariance bound, hence $\mathcal S\ge1$ almost surely. Comparing the compact supremum with its maximum with one and using the tail estimate at $a=1+\epsilon$ proves convergence of the full supremum and its mean. Concretely the expected difference is bounded by $E(1-H_s(R))_++\epsilon$ plus that excess, and the first term is $O((1+R)^{-1/2})$. The independent Gaussian norm factor now gives both Haar assertions.

## Checks and interpretation

Run `python -I -B check.py` using Python 3 with NumPy. The [code](check.py) checks the projection kernel from spinors, the eight-spin dihedral projector and field variance at $s=1/2$, and the scaled field characteristic function. [Recorded output](check_output.txt) · [Work log](log.md).

The [article and supplement, Fig. 3 and Eq. (S5)](https://arxiv.org/html/2408.10301v2) study enhanced overlaps and compare Haar and central eigenstates. The fixed-$N$ narrowing of IS energy relative to the central window is essential here. The conclusions do not apply automatically to an energy-matched Haar ensemble, a vanishing central fraction, or increasing $N$ at fixed spin. No assumption about chaotic eigenvectors or level spacings is used.
