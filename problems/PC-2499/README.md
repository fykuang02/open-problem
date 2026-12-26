# PC-2499 · A conditional law for the projected Fock-to-Hartree ratio

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002499/)

For two links based at distinct nodes of the Haar SU(2) network, the entire projected-ratio law reduces to a mixture of explicit two-real-variable integrals. The inputs are a ratio of spin-summed intensities and two local complex overlaps. The reduction is exact at finite size, including after selection by eigenphase spacing. We give a uniform logarithmic asymptotic for the sign weight in the intensity-imbalanced regime and finite-size data for the remaining mixture.

### 1. What has to be measured

Write $a_i,b_i\in\mathbb C^2$ for the two wavefunctions at the two links, before projection. Assume positive spin-summed intensities $A_i=\|a_i\|^2$, $B_i=\|b_i\|^2$. Define

$$
 S=\sqrt{\frac{B_1 A_2}{A_1 B_2}},\qquad
 c_i=\frac{a_i^\dagger b_i}{\sqrt{A_i B_i}},\qquad
 d_i=\sqrt{1-|c_i|^2}.
$$

The common phase of the $c_i$ is immaterial. At each node a spin-independent scattering matrix mixes the two incoming links. Use spin frames on outgoing links at their origins. Changing the frame at each node by $G_x\in{\rm SU}(2)$ sends a link rotation on $x\to y$ to $G_y U_{xy}G_x^\dagger$. This preserves the independent Haar law and conjugates the network map. Eigenphases, the selection of an ordered nondegenerate pair, intensities and the overlaps up to common phase are preserved. Thus the conditional expectation of any bounded test of $X$ can be computed by adding independent Haar frame rotations at the two origins. The argument applies to phase windows and gap bins, without reweighting by the projected intensities.

A Haar spin projection is a uniform complex unit row. In a local orthonormal basis with first column $a_i/\|a_i\|$, the ratio of its second and first components has the standard complex Cauchy density

$$
 f(z)=\frac{1}{\pi(1+|z|^2)^2}
$$

by the ratio of independent complex Gaussians. The second basis vector can absorb the phase of the perpendicular component of $b_i$. Hence conditional on the invariants,

$$
 R\ \overset{\rm law}=\ S\,\frac{c_1+d_1 Z_1}{c_2+d_2 Z_2},
 \qquad Z_1,Z_2\ {\rm independent\ with\ density}\ f .
$$

This is a distributional identity for a gauge-averaged ensemble. Two outgoing channels of the *same* node would use the same Haar row in their respective original spin coordinates and would not have independent ratios.

### 2. An explicit kernel for both signs

For $0<u<1$, the event $X=2\operatorname{Re}R/(1+|R|^2)>u$ is the disk of center $1/u$ and squared radius $u^{-2}-1$ in the complex $R$ plane. Put $v=c_2+d_2 z$, $\sigma=Sd_1$,

$$
 r_0^2=(u^{-2}-1)|v|^2,\qquad
 a=\sigma^2+|S c_1-v/u|^2-r_0^2 .
$$

Then the conditional upper tail is

$$
 K_u(S,c_1,c_2)=
 \int_{\mathbb C} f(z)
 \frac12\left(1-\frac{a}{\sqrt{a^2+4\sigma^2 r_0^2}}\right)\,d^2z .
$$

If $\sigma=0$ use the strict indicator $a<0$ inside the integral. To verify the formula, write $Z_1=g_2/g_1$ for a Haar row. The disk condition becomes

$$
 |(S c_1-v/u)g_1+\sigma g_2|^2-r_0^2|g_1|^2<0.
$$

The two eigenvalues of this Hermitian quadratic form have sum $a$ and product $-\sigma^2r_0^2$. In their eigenbasis the squared modulus of one component is uniform on $[0,1]$, giving the displayed expression. The lower tail $\Pr(X<-u)$ uses $-c_1$ in place of $c_1$. The sign change in the problem uses $u=1/2$. With at least one $d_i>0$ there is no threshold atom, so the weight below $1/2$ is the complement. With both $d_i=0$ use the deterministic value.

For any spacing selection the answer is the average of this kernel over the corresponding invariant data at $(r,\delta\omega,L)$. It depends only on $S,|c_1|,|c_2|$ and the relative phase (phase absent if an overlap vanishes). In contrast, the conditional **ratio of means** is

$$
 \frac{\mathbb E_{\rm frame}F}{\mathbb E_{\rm frame}H}
 =\frac{2S\operatorname{Re}(c_1\overline{c_2})}{1+S^2}.
$$

This follows from the mean rank-one spin projector $I/2$ at each node. On taking the full ratio of means the weights are proportional to $B_1 A_2+A_1B_2$. The identity is not the ordinary mean of $X$. Equal intensities alone permit $X=1$ for parallel spinors at both sites with equal phases, or a broad law when both overlaps vanish.

### 3. A uniform asymptotic at large intensity contrast

Let $s=\min(S,S^{-1})$. For either sign and any fixed $0<u<1$,

$$
 \Pr(\pm X>u\mid S,c_1,c_2)=
 2(u^{-2}-1)d_1^2d_2^2\,s^2\log(1/s)+O_u(s^2),
 \qquad s\downarrow0.
$$

In particular the logarithmic coefficient for the upper sign threshold $1/2$ is $6d_1^2d_2^2$. The bound is absolute, including near parallel spinors where the displayed term need not dominate.

Interchanging sites sends $R$ to $1/R$ and leaves $X$ fixed, so take $S=s$. The variables $q_i=c_i+d_i Z_i$ have densities

$$
 f_i(w)=\frac{d_i^2}{\pi(1+|w|^2-2\operatorname{Re}(\bar c_i w))^2}
$$

when $d_i>0$. Point masses when $d_i=0$ lie on the unit circle. Let $D$ denote the target disk for $R$ (or its negative). Its moduli lie between two positive constants depending only on $u$.

Split on $z=q_2$. The contribution of $|z|\le C_u s$ is $O_u(s^2)$ by uniform boundedness of its density near zero. For $|z|\ge1/2$ the event forces $|q_1|\ge c_u/s$, which costs $O_u(s^2)$ uniformly. On the remaining annulus choose $C_u$ large enough that $|wz/s|\ge2$ for $w\in D$. After the substitution $q_1=wz/s$ the joint density element there is

$$
 f_1(wz/s) f_2(z)\frac{|z|^2}{s^2}
 =\frac{d_1^2d_2^2 s^2}{\pi^2 |w|^4|z|^2}
 \left[1+O_u\left(|z|+s/|z|\right)\right].
$$

A degenerate point mass contributes nothing on this region. Integrating the error gives $O_u(s^2)$, and the leading radial integral is $2\pi\log(1/s)+O_u(1)$. Finally inversion preserves each disk and has area Jacobian $|w|^{-4}$, so its integral over $D$ is $\pi(u^{-2}-1)$. This proves the asymptotic.

### 4. A finite-network scaling check

Use an $L\times L$ periodic checkerboard of nodes. Even nodes emit horizontally, odd nodes vertically. Channels are ordered by positive and negative directions. Scattering is the real Hadamard matrix divided by $\sqrt 2$ (entries of the unnormalized matrix are $1,1,1,-1$). Independent Haar link rotations precede scattering at the destination. We diagonalize the two-step return map on even nodes around eigenvalue one, dividing its eigenangles by two on the branch near zero. Both eigenvectors have the same constant normalization conversion to the full network, canceling from all ratios.

Use the two smallest positive phases with the second below $12L^{-7/4}$, and bin $g=L^{7/4}(\phi_2-\phi_1)$ at 1. The exponent uses the class-C density-of-states dimension $x_{(1)}=1/4$ in two dimensions. This fixes a spacing convention up to an overall constant. Sample positively oriented horizontal links with origins separated by $r$ along the row. For each invariant pair the remaining one complex integral uses 128 independent Cauchy draws. Errors in parentheses are approximate standard errors of the kernel estimator across **independent networks**, including its integration noise.

| $L$ | $r$ | networks | $\Pr(X>1/2)$ | $\Pr(X<-1/2)$ | $\mathbb E\lvert\log S\rvert$ |
|---|---|---|---|---|---|
| 4 | 2 | 384 | .1779 (.0031) | .2096 | .6750 |
| 8 | 2 | 320 | .2354 (.0019) | .1754 | .5710 |
| 16 | 2 | 192 | .2984 (.0027) | .1489 | .4681 |
| 32 | 2 | 96 | .3523 (.0046) | .1298 | .3775 |
| 16 | 4 | 192 | .2306 (.0022) | .1792 | .5779 |
| 32 | 8 | 96 | .2289 (.0031) | .1798 | .5841 |
| 16 | 8 | 192 | .1858 (.0026) | .2064 | .6573 |
| 32 | 16 | 96 | .1801 (.0034) | .2091 | .6706 |

At fixed $r=2$ the upper weight grows and the spin-summed imbalance decreases across these sizes. At fixed $r/L=1/4$ the estimates are much closer. At $(32,2)$ the upper weights in $g<1$ and $g\ge1$ are .35785 (.00624) and .34818 (.00656), respectively. The separation is small compared to this uncertainty. The [complete output](check_output.txt) reports all bins, the direct spin projection and the ratio of means. No universal gap independence or exponent is inferred.

### Context and limits

[Karcher, Charles, Gruzberg and Mirlin, Eqs. (300)–(303) and Fig. 3](https://arxiv.org/pdf/2107.06414) distinguish spin projection from total-density similarity and discuss the broad distribution and averaged cancellation. See also [Karcher, Gruzberg and Mirlin](https://arxiv.org/abs/2203.12617) on pure-scaling observables. The kernel and imbalance asymptotic here deal with unweighted sign probabilities. Critical scaling of the full invariant mixture, particularly its overlap and phase statistics at small $r/L$, remains undetermined.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. [Code](check.py) · [Output](check_output.txt) · [Research log](log.md). The independent radial quadrature checks the logarithmic coefficient in the orthogonal-spinor limit.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
