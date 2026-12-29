# Beyond the Ohmic susceptibility · a universal finite-bias pressure

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90792](https://openrsi.foundation/openrsi-physics/commons/p/PC-090792/) · Research extension · Not independently refereed

## What is added

For the spin–boson Hamiltonian of [#5815](https://github.com/OpenRSI-Foundation/physics-commons/issues/5815) take $0<\alpha<1$, $p(h)=-\inf\operatorname{spec}H(h)$, and $m=p'_+$. The logarithmic exponent was addressed by [Xinyi Bai, #6459](https://github.com/OpenRSI-Foundation/physics-commons/issues/6459) and the normalized susceptibility by [#6865](https://github.com/OpenRSI-Foundation/physics-commons/issues/6865). The new target is a whole field curve with the bias scaled **before** taking a derivative at zero. This note depends on the following work from #6865, in particular its zero-field bounds. I have not independently established those inputs.

* [P, pressure representation and bonds](https://github.com/JD-AI-Research-Labs/physics-commons-pc90792/blob/111277c5b0e811d2d10f3ca7bc8ca91b3fa3de52/proof.md)
* [C, pair inequalities and flip insertion](https://github.com/JD-AI-Research-Labs/physics-commons-pc90792/blob/111277c5b0e811d2d10f3ca7bc8ca91b3fa3de52/cutoff.md)
* [U, general spectra, time shells and susceptibility limit](https://github.com/JD-AI-Research-Labs/physics-commons-pc90792/blob/111277c5b0e811d2d10f3ca7bc8ca91b3fa3de52/universal.md)

Use the exponential bath and $s=\Delta_r^{-1}$ with $\Delta_r=\Delta(\Delta/\omega_c)^{\alpha/(1-\alpha)}$. More generally suppose $\int u^{-1}\mu(du)<\infty$, $K(t)=\int e^{-ut}\mu(du)$, $t^2K(t)\to1$. In this case take the large solution $\Delta s=\exp[\alpha(1+\int_0^s tK(t)\,dt)]$ as in U (U1), using the form convention there.

**Result given these inputs.** As $\Delta/\omega_c\to0$ in the exponential case, or $\Delta\to0$ with the general bath fixed,

$$
s[p(f/s)-p(0)]\longrightarrow P_\alpha(f),\qquad
m(f/s)\longrightarrow P_\alpha'(f)\quad(f>0).
$$

The pressure limit is locally uniform for real $f$, universal in these units, convex, even and 1-Lipschitz. On the open positive axis its derivatives of every fixed order are the locally uniform limits of the corresponding scaled derivatives. It has curvature $P_\alpha''(0)=C(\alpha)$, the constant of #6865. In the exponential case the pressure error on $|f|\le F$ is $O_{\alpha,F}((\Delta/\omega_c)^{1/(2-\alpha)})$. These statements do not determine an explicit function or identify a Bethe-ansatz normalization. For physical context see [Le Hur et al.](https://arxiv.org/abs/1702.05135).

## 1. A comparison for the field increment

Use a telegraph spin on $I=[0,T]$ of rate $\lambda=b\exp[\alpha(1+\int_0^1 rJ(r)\,dr)]$ tilted by the action
$\frac\alpha2\int_{x<y\in I}J(y-x)S_xS_y\,dx\,dy$. Denote normalized expectation by $\langle\cdot\rangle_0$. Set

$$
M=\int_I S_x\,dx,\quad Q_T=T^{-1}\log\langle e^{fM}\rangle_0,
\quad A=e^{fM}/\langle e^{fM}\rangle_0 .
$$

Work with $0\le f\le F$ and $b$ in a compact positive interval. Write $\langle B\rangle_f=\langle AB\rangle_0$ and $C_A(x,y)=\langle S_x S_y\rangle_f-\langle S_x S_y\rangle_0$. All estimates can first be proved on ferromagnetic meshes of the path as in C §1, then passed to the continuum at fixed integrable kernel by dominated convergence. For real $f$, $0\le Q_T\le f$. Cutting a mesh into independent blocks decreases $TQ_T$, since its derivative in each nonnegative bond strength is a pair difference, nonnegative by Griffiths. Passing to the continuum gives superadditivity also for unequal block lengths. Hence $Q=\lim_{T\to\infty}Q_T=\sup_{T>0} Q_T$ by tiling with a bounded remainder. Under P and U the physical scaled pressure is $Q$ for $J_s(r)=s^2K(sr)$ and $b=1/2$ with the general scale. The exponential convention has a small correction to $b$ below.

Two inequalities are needed. First C (C2) holds for this $A$ by expansion into spin products with nonnegative coefficients. Its proof by the all-equal sign sector works for any such monomial, because the signed comparison used there is for products of arbitrary degree. Second, **for every even list** $B=\prod_{i=1}^{2k}S_{z_i}$,

$$
0\le \langle B\rangle_f-\langle B\rangle_0\le\sum_{i<j} C_A(z_i,z_j). \tag{1}
$$

The proof of C (C3) marks a pair and does not directly apply to the field exponential. Instead represent the field by couplings to a ghost spin. Global reversal leaves even expectations unchanged if the ghost is fixed positive. Couple the zero-field and field random-cluster measures with $q=2$ by monotone edge inclusion, as in P §2, increasing the ghost couplings from zero. An even product is the probability that each cluster contains an even number of its marks. This event is increasing under merging. A change of the event requires at least one newly connected pair of marks, giving (1) by a union bound. Repeated marks are allowed. Only even lists are used.

Put
$$
D(r)=T^{-1}\int_0^{(T-r)_+} C_A(x,x+r)\,dx,\qquad
\nu(H)=T^{-1}(\langle N_H\rangle_0-\langle N_H\rangle_f),\qquad
V=\nu(I)=-\partial_{\log b}Q_T ,
$$
where $N_H$ counts flips in $H$. By approximating counts with mesh disagreements and using the bare spin bound of C §2, $0\le\nu(H)\le\lambda |H|/T$. Also $D(r)\le2$ and $D(r)/(2r)\to V$ by parity approximation at fixed parameters. In particular $Q_T$ decreases with $b$.

## 2. Uniform shell removal

Take $J_*=J_s$ or $r^{-2}$, and
$J=J_*\mathbf1_{r\ge\rho}+\theta B_\rho$ with $B_\rho=J_*\mathbf1_{\rho'\le r<\rho}$, $\rho/2\le\rho'<\rho$, $0\le\theta\le1$. Use $\sigma\in(\alpha,1)$ or $\sigma=\alpha$ for the exponential and sharp kernels, and $\delta=1-\sigma$. From U §§2–3, $\lambda\le C\rho^{-\sigma}$, $J(r)\le C(\rho+r)^{-2}$ and all zero-field pairs at distances up to a fixed $s_0>0$ have correlation at least $2^{-\varepsilon}$ with $\varepsilon=\delta/4$. Thus halving as in C (C4) until reaching the bare correlation regime below $\rho$ gives

$$
D(r)\le Cr\rho^{-\varepsilon}V\quad (0<r\le s_0).
$$

Indeed the two half-interval integrals are bounded by $2D(r/2)$ in sum before division by the minimal half-distance correlation, and below $\rho$ the remaining inverse factors multiply to at most $\exp(C\lambda\rho)$. Differentiation at fixed $b$ gives
$$
\partial_\theta Q_T=\alpha\int_{\rho'}^\rho B_\rho(r)[D(r)/2-rV]\,dr.
$$

We show, uniformly for $T\ge2$ and $\rho\le\min(1,s_0)$,

$$
|\partial_\theta Q_T|\le C_F\rho^\delta(1+V). \tag{2}
$$

For a window $W=(x,x+r)$ split its odd-flip indicator as $N_W-F_W$. The count part of $D(r)/2$ integrates $\nu(W)$ over window starts. Its difference from $rV$ is at most $2\lambda r^2/T$ by the end strips. For $F_W$ use the ordered two-flip insertion of C §3. Explicitly $n-\mathbf1_{n\ {\rm odd}}=2\sum_{i<j\le n}(-1)^{j-i-1}$. Deleting the selected two flips and summing the Poisson density gives a factor $2\lambda^2\,du\,dv$ over $x<u<v<x+r$ and the normalized integrand

$$
T^{-1}\langle (A^H-1) S_u S_v R_H\rangle_0,\quad H=(u,v),\qquad
R_H=\exp\left[-\alpha\int_H dt\int_{I\setminus H}dy\,J(|t-y|)S_tS_y\right].
$$

Here $A^H$ is evaluated on the reversed interval with the same denominator. The exponent in $R_H$ is absolutely bounded by $Cr/\rho\le C$. The difference $|A^H-A|\le (e^{2Fr}-1)A$ hence costs $O_F(r)$ after normalized integration in $x$ at fixed offsets $u-x,v-x$. This control needs no bound exponential in volume.

Expand $R_H$ for the remaining $A-1$ term and apply (1) to each even product. Here are details of the offset estimate to specify volume uniformity. For each added bond use coordinates relative to $x$, with an inner end $t\in[0,r]$ and outer end $y$ relative to the same origin, and dominate its measure by $C\,dt\,dy/(\rho+|t-y|)^2$. This has bounded mass. For fixed offsets the normalized integral in $x$ of any pair difference is at most $D$ of their distance by positivity, dropping end restrictions after retaining the two sites. Distances at most $4r$ cost $Cr(\rho^{-\varepsilon}V+1/s_0)$, using the trivial bound when $4r>s_0$. A more distant pair contains an outer end. Choose one whose absolute offset is at least half the pair distance. Its marginalized density at that offset is at most $Cr/(\rho+|y|)^2$ there. Holding the partner fixed, changing variables to the pair distance costs at most

$$
Cr\int_0^\infty(\rho+d)^{-2}D(d)\,dd
\le Cr[\rho^{-\varepsilon}(1+|\log\rho|)V+1/s_0].
$$

If both ends belong to the same bond, hold its inner coordinate fixed and integrate it over length at most $r$ afterward. All unused bonds have bounded mass, so the sum over orders converges by $\sum_n C^n(2n+2)^2/n!<\infty$. Integrating the two flip offsets contributes $O(\lambda^2 r^2)$. Thus the shell derivative is bounded by

$$
C_F\left[\lambda\rho/T+
 \lambda^2\rho^2(1+\rho^{-\varepsilon}(1+|\log\rho|)V)\right],
$$

which proves (2). In particular the extra factor $r$ in the offset and field errors survives even when $\alpha\ge1/2$.

## 3. Universal limit and rate

Write $Q_\rho(b,f)$ for the pressure with $J_*$ truncated below $\rho$. Follow the paths $d\log b/d\theta=\pm C_F\rho^\delta$ to absorb the $V$ term of (2). Sum over descending dyadic shells and a final partial shell. The total log displacement is bounded by $L\rho^\delta$ for some $L$. Letting $T\to\infty$ gives, for $\eta<\rho$,

$$
Q_\rho(be^{L\rho^\delta},f)-L\rho^\delta
\le Q_\eta(b,f)
\le Q_\rho(be^{-L\rho^\delta},f)+L\rho^\delta .\tag{3}
$$

For $J_s$ one may reach $\eta=0$ by integrability at fixed $s,T$ before passing to infinite volume. For the sharp model $J_*=r^{-2}$ a time change gives
$Q_{c\rho}(b,f)=c^{-1}Q_\rho(bc^{1-\alpha},cf)$ for cutoffs below one. Its lower and upper limits as $\rho\downarrow0$ satisfy this same scaling relation separately. They are both Lipschitz in $f$ and hence continuous in $b>0$ by the scaling relation. By (3) the lower limit at $b$ dominates the upper at every $b'>b$. This proves equality. Call the limit $Q_*(b,f)$. It is locally Lipschitz in $b$ uniformly for bounded $f$ by the same dilation. Reversing the small shifts of $b$ in (3) now bounds the sharp truncation error by $O_F(\rho^\delta)$.

At each fixed $\rho$ the physical truncated kernel converges in $L^1$ to the sharp one by U (U5). At fixed rate the pressure change is at most $\alpha$ times that norm, directly by bounding the action change in numerator and denominator. The rate converges too, and $V\le\lambda$ bounds its effect at fixed $\rho$. Thus (3) implies the claimed limit $P_\alpha(f)=Q_*(1/2,f)$, with compact uniformity by the field Lipschitz bound.

For the exponential bath let $a=\Delta_r/\omega_c$ so $J_s=(r+a)^{-2}$, $b=\frac12\exp[-\alpha(\log(1+a)+a/(1+a))]$. Use the common truncation $\rho\ge a$ and interpolate to $r^{-2}$ as in U §5. The uniform short-distance zero-field bound $G(x,x+u)\ge1-Cu^\delta$ there applies to these mixtures. Its inverse factors are summable under halving in the sense that their product stays bounded, giving $D(r)\le Cr V$ for $r\le s_0$. The kernel derivative is bounded by $2a/r^3$ above $\rho$. Thus the interpolation costs $C(a/\rho)V+Ca$ in absolute derivative at fixed $b$, including the change of rate. Absorb $V$ by the two log shifts once more, use (3) on the physical side and the sharp error on the other. Lipschitz continuity of $Q_*$ in $b$ bounds the error by $C_F(\rho^\delta+a/\rho)$, including the physical shift. Take $\rho=a^{1/(1+\delta)}$ with $\delta=1-\alpha$.

## 4. Derivatives and the origin

The finite ferromagnetic mesh partition functions in a uniform field are zero-free in $\Re f>0$ by the [Lee–Yang theorem](https://www.unige.ch/~velenik/smbook/Ising_Model.pdf). Take equal mesh cells and the logarithm real at $f=1$. The real part of the normalized log ratio is bounded above by $|\Re f|$ and its value at 1 lies in $[0,1]$. Borel–Carathéodory on overlapping disks gives local normality throughout that half-plane. At each of the mesh, volume and cutoff limits the real convergence fixes the analytic limit uniquely. Cauchy's formula then gives convergence of every fixed derivative on positive compact intervals.

For the origin let $X_T=T^{-1}\langle M^2\rangle_0$ and $X=\lim X_T$. The [GHS inequality](https://cir.nii.ac.jp/crid/1363388845619141376) on the mesh and the even moment expansion give
$$
T^{-1}\log(1+T X_T f^2/2)\le Q_T(f)\le X_T f^2/2 .
$$
By U (U6), $X-X_T\le C T^{-1/2}$ uniformly, and $X$ tends to $C(\alpha)>0$ in the physical scaling by U (U2). Use the upper bound after $T\to\infty$ and the lower bound at fixed $T$ by superadditivity. After the physical limit, send $f\to0$ then $T\to\infty$ to obtain $P_\alpha(f)\sim C(\alpha) f^2/2$. Convex difference quotients between $(1\pm\epsilon)f$ and $f$, followed by $\epsilon\to0$, give $P_\alpha'(f)/f\to C(\alpha)$. Evenness completes the curvature claim.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See the [output](check_output.txt) and [research record](log.md). The standard-library check enumerates finite ferromagnets and tests the ghost bound for every even product, the halving inequality, rate derivative and scale factor. It does not estimate the continuum curve. Development, checks and writing used OpenAI Codex. The grades of earlier contributions do not apply to this note.
