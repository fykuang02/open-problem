# H20. A spectral certificate beyond half a hopping unit

**Physics Commons PC-4354 · H20 · Feng-Yuan Kuang** This is a partial result on [H20](https://openrsi.foundation/openrsi-physics/hubbard-2d/#H20). It does not settle the intermediate-coupling problem. It is an analytic proof with a finite integer certificate. There is no Lean formalization of the extension.

## Statement

Use hopping one on a periodic nearest-neighbor square lattice of side $L$ divisible by four, with $V=L^2$. Let
$$
H=-\sum_{\langle x,y\rangle,\sigma}(c_{x\sigma}^\dagger c_{y\sigma}+c_{y\sigma}^\dagger c_{x\sigma})
+U\sum_x n_{x\uparrow}n_{x\downarrow},
\qquad
K=\sum_x(-1)^{x_1+x_2}c_{x\downarrow}c_{x\uparrow}.
$$
Each bond occurs once. For $N=7V/8$, every fixed-total-number ground vector $\psi$ satisfies $K\psi=0$ throughout each interval $0<U\le U_{\max}$ in the following table.

| Minimum $L$ | 20 | 24 | 28 | 32 | 36 | 40 | 44 | 48 | 52 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $U_{\max}$ | 0.370 | 0.440 | 0.470 | 0.485 | 0.494 | **0.501** | 0.505 | 0.508 | **0.510** |

This is minimum pseudospin since $[K,K^\dagger]=V-\widehat N$ and $(N-V)/2<0$. The statement includes every ground vector at $N_\uparrow=N_\downarrow=7V/16$. The fixed-total ground space carries physical spin rotations, since hopping is spin independent and the interaction is $Un_x(n_x-1)/2$ on each site. At even total number, every spin multiplet contains a vector of spin projection zero, so the balanced minimum equals the global fixed-total minimum. We do not address higher minima imposed by a magnetization constraint.

The [OpenRSI H20 proof](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/tree/a1992a2d6795ab26172d34e8d69c8484cf523824/H20-pseudospin) uses an electron-stability reduction. [Haoyu Sun's submission #8024](https://github.com/OpenRSI-Foundation/physics-commons/issues/8024) and [report](https://github.com/DavetheSlayer/pc-4354-hubbard-2d/blob/954400481071d2ed437e4cccb216c8e62ae80710/h20/REPORT.md) establish a weak-coupling bound up to $0.36$ at $L\ge32$. Our [earlier calculation](../EARLIER.md) uses a common Hermitian conditional matrix and a density covariance estimate to reach $0.460$ at $L\ge80$. Below we use both spectral inequalities for that matrix, a free trial energy, and a new variance estimate for a signed Fourier kernel. The proof does not require any of the earlier numerical certificates.

## 1. Reduction and the energy constraint

Write $H'=H-U\widehat N/2$ and let $E(m)$ be its fixed-total-number minimum. We have $[H',K]=0$. The shifted on-site energies of empty and doubly occupied sites coincide, and the hopping commutator on each bond is proportional to the sum of the two opposite sublattice signs. If $K\psi\ne0$ for a ground vector at $N$, then $E(N-2)\le E(N)$. Choose $M$ minimizing $E$ on $\{N-2,N-1\}$. Thus
$$
E(M)\le E(M+1),\qquad E(M)\le E(N).
\tag{1}
$$
Average a minimizing state at $M$ over translations and spin exchange, denoting the expectation by $\omega$. Define
$$
\nu=M/(2V),\quad \nu_0=7/16,\quad
\nu_0-1/V\le\nu\le\nu_0-1/(2V),\qquad
G=\nu(1-\nu)\le g=\nu_0(1-\nu_0).
$$
A bar denotes the uniform momentum average. With $T_{kx}=e^{-ik\cdot x}/\sqrt V$, put
$$
c_k=\sum_x T_{kx} c_{x\uparrow},\quad
d_k=\sum_x T_{kx}n_{x\downarrow}c_{x\uparrow},\quad
\varepsilon_k=-2(\cos k_1+\cos k_2),
$$
$$
n_k=\omega(c_k^\dagger c_k),\quad p_k=1-n_k,\quad
b_k=\nu n_k-\operatorname{Re}\omega(c_k^\dagger d_k).
$$
In particular $\overline n=\nu$. The first inequality of (1) gives $\omega(c_k[H',c_k^\dagger])\ge0$. The commutator is $(\varepsilon_k-U/2)c_k^\dagger+Ud_k^\dagger$, and $\operatorname{Re}\omega(c_kd_k^\dagger)=\nu p_k+b_k$ by the canonical anticommutation relations (CAR).

Set $U_*=51/100$, $t=U/U_*$, $z_k(t)=t/16-\varepsilon_k/U_*$. Throughout the proof $0<t\le1$. Multiplying the addition inequality by $t/U$ and using $\nu\le\nu_0$ gives
$$
t b_k\ge z_k(t)p_k.
\tag{2}
$$
This holds on **all** modes, including positive energies. We retain the signed $z_k(t)$.

For the second inequality of (1), take a trial state at **$N$** made of two independent mixtures of plane-wave Slater determinants, each with exactly $\nu_0 V$ particles. Let $K_{\rm tr}$ be a certified upper bound on their combined kinetic energy per site. The trial double occupancy is $\nu_0^2$. Our state at $M$ has kinetic energy $2\overline{\varepsilon n}$ and double occupancy $\nu^2-\overline b$, by Fourier inversion. Hence
$$
2\overline{\varepsilon n}-U\overline b
\le K_{\rm tr}+U[(\nu_0^2-\nu_0)-(\nu^2-\nu)]\le K_{\rm tr}.
\tag{3}
$$
The last sign uses $\nu\le\nu_0<1/2$. Equations (1) and (3) account for the difference of particle numbers even if $M$ is odd.

## 2. Keeping the full spectral interval

Measure all $N_j=n_{j\downarrow}$ simultaneously, with outcome $\zeta_j$. Write $\omega_\zeta$ for conditioning on any outcome of positive probability and $\mathbb E$ for its classical average. Define
$$
A_{k l}=\omega_\zeta(c_k c_l^\dagger),\qquad
Z=T\,\mathrm{diag}(\zeta_j-\nu)\,T^\dagger .
$$
The spectral projectors commute with the up-spin algebra. By the CAR on every linear combination of the up modes, $A=A^\dagger$ and $0\le A\le I$. There is no assumption on its rank. The order of multiplication is fixed by the following identities.
$$
\mathbb E A=\mathrm{diag}(p),\qquad \mathbb E Z=0,\qquad
\operatorname{Re}\mathbb E(AZ)_{kk}=b_k .
$$
The first follows from translation invariance. For the last, in each measurement sector $d_k^\dagger-\nu c_k^\dagger=\sum_l c_l^\dagger Z_{lk}$ on that sector, and the real part of $\omega(c_k(d_k^\dagger-\nu c_k^\dagger))$ equals $b_k$.

Use $\sigma=1/2$ as a scalar energy multiplier. Choose real $q_k>0,h_k\ge0,r_k$ and a scalar $F>0$, all independent of $t$. Define
$$
H_k=h_k+\sigma U_*/2,\quad
m_k=1+2\sigma\varepsilon_k-2z_k(t)h_k+Ft^2r_k,\qquad
\mathcal M=\mathrm{diag}(m)+t\{\mathrm{diag}(H),Z\}.
$$
Use $\mathrm{tr}=\mathrm{Tr}/V$. Add $2\overline{h(t b-z(t)p)}$ and $\sigma(K_{\rm tr}+2\overline{\varepsilon p}+U\overline b)$ to $\overline p$. Both are nonnegative by (2), (3) and $\overline\varepsilon=0$. Thus
$$
\overline p\le\sigma K_{\rm tr}+\mathbb E\,\mathrm{tr}(\mathcal M A)-Ft^2\overline{rp}.
\tag{4}
$$
In expanding the right side of (4), the two orders of the cross term combine to twice its real part by Hermiticity and cyclicity of the trace.

Define diagonal matrices $X_\pm$ and a matrix $Y$ by
$$
(X_\pm)_{kk}=\frac{m_k\pm q_k}{2\sqrt{q_k}},\qquad
Y_{kl}=t\sqrt{q_l}\frac{H_k+H_l}{q_k+q_l}Z_{kl},\qquad
C_\pm=(X_\pm+Y)(X_\pm+Y)^\dagger.
$$
Then $\mathcal M=C_+-C_-$. Indeed $X_+^2-X_-^2=\mathrm{diag}(m)$, and with $D=\mathrm{diag}(\sqrt q)$ the cross term is $DY^\dagger+YD=t\{\mathrm{diag}(H),Z\}$. For every outcome,
$$
\mathrm{tr} C_+-\mathrm{tr}(\mathcal M A)=
\mathrm{tr}(C_+(I-A))+\mathrm{tr}(C_- A)\ge0 .
$$
This is a certificate for the whole interval $0\le A\le I$. It also bounds $\mathrm{tr}[(\mathcal M)_+]$, the exact maximum of $\mathrm{tr}(\mathcal M A)$ over that interval, by testing the positive spectral projection.

Put $\mu(Q)=\mathbb E|Z_{k,k+Q}|^2$. This is independent of $k$, even, and sums to $G$ by Parseval. The linear terms in $Z$ vanish in $\mathbb E\,\mathrm{tr} C_+$. Pairing $k,l$ and $l,k$ in the quadratic term gives
$$
\mathbb E\,\mathrm{tr}(\mathcal M A)
\le\overline{\frac{(q+m)^2}{4q}}+
\frac{t^2}{2}\sum_Q\mu(Q)\,\frac1V\sum_k
\frac{(H_k+H_{k+Q})^2}{q_k+q_{k+Q}} .
\tag{5}
$$
No independence assumption is made about the entries of $Z$.

## 3. Randomized grid labels

We explain how the same finite certificate can control arbitrarily large tori. A label $i$ runs over a $B\times B$ reference grid of angles $\theta_i=2\pi i/B$. Conditional on an actual momentum $k$, let $i$ have probabilities $P_i(k)$ such that a uniform $k$ gives a uniform $i$. Write $\langle\cdot\rangle_B$ for uniform label average. Use three rational tables $q_i>0,h_i\ge0,r_i$. In (4) and (5), $q_k,h_k,r_k$ mean their conditional expectations given $k$. Write $H_i=h_i+\sigma U_*/2$. The label construction is independent of the quantum state.

The function $(a,b)\mapsto a^2/b$ is convex for $b>0$ by Cauchy–Schwarz. The diagonal cost in (5) is therefore bounded above by its average with the actual $\varepsilon_k$ and the sampled $q_i,h_i,r_i$. In the second cost use two independent labels given $k,k+Q$, also at $Q=0$. Thus its inner mean is at most
$$
\mathcal K(Q)=\frac1V\sum_{k,i,j}P_i(k)P_j(k+Q)R_{ij},
\qquad R_{ij}=\frac{(H_i+H_j)^2}{q_i+q_j}.
$$
In particular $0\le\mathcal K(Q)\le K_*=\langle 2H_i^2/q_i\rangle_B$ since $R_{ij}\le H_i^2/q_i+H_j^2/q_j$.

For $20\le L<768$ we take $B=L$ and identify the label with the actual momentum. For $L\ge768$ use $B=384$ and the product kernel
$$
P_i(k)=B^{-2}P(k_1-\theta_{i,1})P(k_2-\theta_{i,2}),\qquad
P(x)=\frac2B\left|\sum_{j=1}^{B-1}\sin(\pi j/B)e^{ijx}\right|^2.
\tag{6}
$$
The coefficients $\lambda_a$ of $P$ are the autocorrelations of the unit vector $s_j=\sqrt{2/B}\sin(\pi j/B)$, $1\le j<B$, extended by zero. They are real, even, nonnegative, vanish for $|a|>B-2$, and $\lambda_0=1$. The neighbor recurrence for sines gives $\lambda_1=\cos(\pi/B)$. Summing (6) over $i$, or averaging over $k$, selects only constant modes. Thus the probabilities sum to one and the marginal on labels is uniform. Conditional on $i$ the two components of $k$ are independent and
$$
\mathbb E(\varepsilon_k\mid i)=\lambda_1\varepsilon_{\theta_i},\qquad
\operatorname{Var}(\varepsilon_k\mid i)\le 80/B^2 .
\tag{7}
$$
For the mean, multiplying by a cosine raises the degree to at most $B-1<L$. Each coordinate has conditional mean squared chord distance $2(1-\lambda_1)\le10/B^2$ from its label, which bounds the variance of its cosine. Add the two variances with the hopping factor squared. In the direct case the mean is the exact grid energy and the variance is zero.

For the trial in (3), select $7B^2/16$ low-energy labels with indicator $f_i$. The lifted single-spin occupation $f(k)=\sum_i P_i(k) f_i$ is in $[0,1]$ with sum $7V/16$. It is realizable as a mixture of Slater determinants at this exact count. Indeed an extreme point of the cube intersected with that sum hyperplane cannot have two fractional entries by an opposite perturbation, and cannot have just one by integrality. Take independent copies for the two spins. The combined trial kinetic energy is $2\langle\varepsilon_{\theta_i} f_i\rangle_B$ in the direct case, multiplied by $\lambda_1$ in the tail. A negative reference upper bound can therefore be multiplied by $1-5/B^2\le\lambda_1$ for an upper bound in the tail.

### Fourier transfer

Define $\mathcal K_B(J)=\langle R_{i,i+J}\rangle_B$ and let $A_b$ be its normalized Fourier coefficients on the reference grid. For functions of actual transfer momentum use $\widehat f_j=V^{-1}\sum_Q f(Q)e^{-iQ\cdot j}$. All kernels here are even and real. For the tail,
$$
\widehat{\mathcal K}_j=\lambda_{j_1}^2\lambda_{j_2}^2 A_{j\bmod B}.
\tag{8}
$$
Use centered integer representatives of $j$ modulo $L$. To verify (8), take Fourier coefficients in $Q$ first, then average in $k$. The two factors $P$ must use opposite frequencies, since $2(B-2)<L$. The remaining phase is the Fourier character of the reference difference $J$. There is no aliasing of the supported frequencies modulo $L$. In particular, the argument does not require $B$ to divide $L$.

For any residue $b$ modulo $B$, $\sum_{a\equiv b\bmod B}\lambda_a$ is the cyclic autocorrelation of the same unit vector extended to length $B$ by $s_0=0$. It is at most one by Cauchy–Schwarz. Consequently the factors in (8) attached to each reference frequency are nonnegative with sum at most one. Only $j=0$ can have a nonzero factor over the zero reference frequency. The mean is $A_0$ in either case. The following bounds on the reference coefficients thus also hold for the actual nonconstant coefficients $a_j=\widehat{\mathcal K}_j$ for $j\ne0$, with $a_0=0$.
$$
a_j\ge-\Delta,\qquad \sum_j(-a_j)_+\le T_-,\qquad \sum_j a_j^2\le W.
\tag{9}
$$
In the direct case this follows by identity. No sign assumption on the Fourier coefficients is used.

## 4. A variance estimate for the signed kernel

All commutators in this section are in the **unmeasured** state $\omega$. Put
$$
x(Q)=\sqrt{K_*-\mathcal K(Q)},\qquad X=\sum_j \widehat x_j N_j,\qquad
D=K_*-A_0.
$$
The coefficients of $X$ are real. For $B_Q=V^{-1}\sum_j(N_j-\nu)e^{iQ\cdot j}$, translation invariance and the spectral measurement give
$$
\omega(B_Q^\dagger B_{Q'})=\delta_{Q,Q'}\mu(Q),\qquad
X-\omega(X)=\sum_Q x(Q) B_Q^\dagger .
$$
This includes $Q=0$, since the down-spin count can fluctuate after spin averaging even at fixed total number. Taking the variance gives
$$
\sum_Q\mu(Q)\mathcal K(Q)=G K_*-\operatorname{Var}_\omega X .
\tag{10}
$$
No factor of $V$ multiplies the variance.

For any nonzero $j$ the weight $w(Q)=1-\cos(Q\cdot j)$ is nonnegative with mean one. Its second and fourth moments of $x$ are
$$
\overline{w x^2}=D+a_j,\qquad
\overline{w x^4}=(D+a_j)^2+\sum_l a_l^2-a_j^2-\sum_l a_l a_{j-l}.
$$
This follows by squaring $D-(\mathcal K-A_0)$. All convolution indices here are in the actual group $(\mathbb Z/L\mathbb Z)^2$, even when the coefficients in (9) came from the smaller reference grid. As $\sum_l a_l=\mathcal K(0)-A_0\le D$, the total positive mass is at most $D+T_-$. Each negative product in the convolution has one negative factor of magnitude at most $\Delta$, so the convolution is at least $-2\Delta(D+T_-)$. If $D_-\le D\le D_+$ and $d=D_--\Delta>0$, Hölder interpolation of moments one and four gives
$$
(\widehat x_0-\widehat x_j)^2=(\overline{wx})^2
\ge\frac{(\overline{wx^2})^3}{\overline{wx^4}}
\ge\frac{d^3}{d^2+W+2\Delta(D_++T_-)}\ge F .
\tag{11}
$$
The function $y^3/(y^2+c)$ is increasing for $y>0$, $c\ge0$. The verifier chooses $F$ by rounding the penultimate fraction down to millionths.

Write $a_j^\downarrow=c_{j\downarrow}$ for the fermion operators and $\Gamma_{ij}=\omega((a_i^\downarrow)^\dagger a_j^\downarrow)$. By translations, spin exchange and Parseval,
$$
S_1=\sum_{j\ne0}|\Gamma_{0j}|^2=\overline{(n-\nu)^2}.
$$
Let $v_j=(\widehat x_0-\widehat x_j)\Gamma_{0j}^*$ off the origin and $v_0=0$. If this vector is nonzero, take $a_\eta=\sum_j v_j a_j^\downarrow/\|v\|_2$ and
$Y_0=i((a_0^\downarrow)^\dagger a_\eta-a_\eta^\dagger a_0^\downarrow)$. Its square projects onto single occupancy of these two orthonormal modes, hence its variance is at most one. With the star on $\Gamma_{0j}$ denoting complex conjugation, the CAR give
$$
\omega([X,Y_0])=\frac{2i}{\|v\|_2}\sum_{j\ne0}
(\widehat x_0-\widehat x_j)^2|\Gamma_{0j}|^2 = 2i\|v\|_2 .
$$ Cauchy–Schwarz for the centered observables now gives
$$
\operatorname{Var}_\omega X\ge\|v\|_2^2\ge F S_1.
\tag{12}
$$
When $v=0$ these inequalities follow directly from (11). The use of the unmeasured state is essential because $\Gamma_{0j}$ involves down-spin coherence.

## 5. The scalar contradiction

In (4) and (5) use (10) and (12). For a uniform actual mode $k$ and its random label $i$, the elementary square $(n_k-\nu-r_i)^2\ge0$ gives
$$
S_1\ge 2\overline{r(n-\nu)}-\langle r_i^2\rangle_B.
$$
The $p$ term this produces cancels $-Ft^2\overline{rp}$ exactly. This explains the choice of $Ft^2r_k$ in $m_k$. Using $G\le g$ gives the necessary inequality
$$
\begin{aligned}
1-\nu\le{}&\sigma K_{\rm tr}+\frac{gK_*t^2}{2}\\
&+\mathbb E_{k,i}\!\left[
\frac{(q_i+1+2(\sigma+h_i/U_*)\varepsilon_k-h_i t/8+F r_i t^2)^2}{4q_i}
+Ft^2\left(\frac{r_i^2}{2}+(\nu-1)r_i\right)\right].
\end{aligned}
\tag{13}
$$
Here $1-\nu=\overline p$. The proof tests the left side minus a rigorous upper bound on the right for every allowed $t$ at once.

## 6. Integer certificate and error bounds

The files [multipliers.txt](multipliers.txt) and [verify_spectral.py](verify_spectral.py) specify the entire certificate. The rational multipliers were selected using a floating-point search with a simplified covariance model. Neither the search nor that model enters any inequality in the certificate.

### Grid and elementary operations

Set $S=2^{25}$, $T=10^6$. All scalar comparisons are integer or rational. Put $c_j/S$ for the approximations of $\cos(2\pi j/B)$. On the first quadrant the code replaces $\pi$ by $3.1415926535898$, uses the Taylor polynomial through degree 20, clips at zero and rounds down at scale $S$. The error before rounding is less than $1/S$ by the angle error plus $(8/5)^{22}/22!$. The angle check uses alternating bounds in Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$, obtained by the tangent addition formula with the first-quadrant choice for $\pi/4$. Exact reflections extend the approximation with absolute error at most $2/S$ and $|c_j|\le S$. To form the trial, take the largest $7B^2/16$ entries of $c_i+c_j-4$ and multiply their sum by $-4/(SB^2)$ for a valid kinetic upper bound.

The 321 rows of the table give $T(q,h,r)$ at formal energy knots $-4+j/40$, $0\le j\le320$. The implementation uses linear interpolation at $y=-2(c_i+c_j)/S$ and rounds each component down at scale $T$. This defines the multipliers exactly. No closeness to ideal multipliers is required. In particular a zero or a positive energy is never treated as negative in (2). The label tables and their exact Fourier transforms are invariant under coordinate reflections and exchange. Rounding between the two transform passes can break exchange symmetry in the computed centers. We use the error interval from one representative to enclose the common exact coefficient of its orbit. On $0\le j\le i\le B/2$ each coordinate contributes multiplicity two except at the two endpoints, and exchange contributes two except on the diagonal.

### Fourier certificate for (9)

With $a=8/5$ and $v_i=(q_i-a)/(q_i+a)$, the code checks $|v_i|\le 11/20$, $q_i\ge1/2$ and $0\le H_i\le3/2$. Use
$$
\frac1{q_i+q_j}=\frac{(1-v_i)(1-v_j)}{2a}\sum_{m\ge0}v_i^m v_j^m.
$$
Truncating before $m=18$ leaves an error in $R_{ij}$ of magnitude at most $9(11/20)^{36}$, since $R_{ij}\le9$ and the discarded fraction is $(v_i v_j)^{18}$. This also bounds the error in each normalized Fourier coefficient. Let
$$
Z_{m,p}(i)=(1-v_i)v_i^m H_i^p,\quad p=0,1,2.
$$
A normalized correlation on the grid transforms to the product of transforms with one factor conjugated. Here each transform is real by reflection. Thus the truncated value of $A_b$ is
$$
\frac1a\sum_{m=0}^{17}
\left(\widehat Z_{m,0}(b)\widehat Z_{m,2}(b)+\widehat Z_{m,1}(b)^2\right).
$$

Each $S Z_{m,p}$ is floored exactly. Call the resulting array $J$ and check $|J|\le3S$. The two-dimensional transform is computed by two one-dimensional cosine transforms on folded arrays, using the above $c_j$ with the endpoint multiplicities. The exact and approximated normalized transform matrices each have maximum absolute row sum at most one, and their difference has absolute row sum at most $2/S$. Comparing the two transforms on the already rounded input $J$ by telescoping costs at most $2\cdot 3S(2/S)=12$ scaled units. The input and the two intermediate divisions contribute at most three more. The implementation allows $E=16$ units. For the scaled transformed values $u,v,w$ of powers $0,1,2$, a valid radius for $uw+v^2$ is
$$
E(|u|+|w|+2|v|+2E).
$$
After accumulating over $m$, divide by $a S^2$ and include the geometric tail. Rounding the tail radius up gives enclosures for every $A_b$. The verifier uses their lower endpoints for the negative part and absolute upper bounds for the squared sum in (9). For $K_*$ it rounds each $2H_i^2/q_i$ down in units $10^{-15}$ for a lower mean and adds $10^{-15}$ for an upper mean. Subtract the enclosure for $A_0$ to enclose $D$ in (11). In (13) the code uses the tighter upper mean obtained by rounding every summand up. It checks that this lies in the first enclosure.

The NumPy arrays are signed 64-bit integers. Each unnormalized dot product has absolute sum at most $4BS^2$ using the checked input and intermediate bounds. Each product sum $uw+v^2$ has absolute value at most $32S^2$ by $|u|,|v|,|w|\le4S$. The radius is smaller since $E<S$. Both $4BS^2$ and $32\cdot18 S^2$ are checked below $2^{63}$. Products outside these arrays use Python integers.

### The entire coupling interval

Let $c=1-5/B^2$, $e=8/S+1/(3B^2)$ and $v=80/B^2$ for the tail. By (7), the conditional mean of $\varepsilon$ differs from $cy$ by at most $e$, and the conditional variance is at most $v$. Indeed $0\le\cos(\pi/B)-c\le1/(12B^2)$ by the degree-four cosine bound checked in the code and $|\varepsilon_{\theta_i}|\le4$. For the direct sizes use $c=1$, $e=8/S$, $v=0$.

In the square of (13) put
$$
b=2(\sigma+h_i/U_*),\qquad a=q_i+1+bcy,\quad l=-h_i/8,\quad w=F r_i .
$$
The conditional expectation of the squared numerator is bounded above by
$$
(a+lt+wt^2)^2+2(|a|+|l|+|w|)be+b^2(v+e^2).
$$
For $L_{\min}=L$ directly or $768$ in the tail, use
$(\nu-1)r_i\le(\nu_0-1)r_i+|r_i|/L_{\min}^2$.
On the left of (13) use $1-\nu_0+1/(2L^2)$ directly and $1-\nu_0$ in the tail. The cost coefficients are individually rounded up at scale $10^{15}$ before subtraction. Since $t\ge0$ this gives a polynomial lower bound $\sum_{i=0}^4 g_i t^i$ on the contradiction margin.

For $t_{\max}=U_{\max}/U_*$ the verifier checks all five rational Bernstein coefficients
$$
B_j=\sum_{i=0}^j g_i t_{\max}^i\binom ji\big/\binom4i,\qquad 0\le j\le4 .
$$
Indeed on $t=t_{\max}s$, $0\le s\le1$, the polynomial is $\sum_j B_j\binom4j s^j(1-s)^{4-j}$ by binomial expansion. The basis is nonnegative and sums to one. Strict positivity proves the contradiction on the entire interval and hence the claim by (1). We make no claim at the excluded physical point $U=0$.

## 7. Reproduction and limits

With Python 3.10 or newer and NumPy installed, run from this directory.

~~~text
python -I -B verify_spectral.py --jobs 6
~~~

The [recorded run](check_spectral.txt) used Python 3.14.0 and NumPy 2.4.3. The worker count changes only the scheduling of independent finite grids. Use `--tail-only` for a fast check of all $L\ge768$. Each direct row gives $L$, $1000U_{\max}$, $10^6 F$ and the lower margin rounded down in units $10^{-15}$. All 187 direct cases $L=20,24,\ldots,764$ pass. The smallest margin over these checks is at least $86042025574/10^{15}$ at $L=48$. Among the direct cases with $U_{\max}=0.510$ it is at least $133881903928/10^{15}$ at $L=52$. The uniform tail margin is at least $267603817829/10^{15}$. These are margins in (13). They do not bound an excitation energy or establish superconducting order.

### Independent arithmetic checks

Run `python -I -B audit_transform.py` to reproduce [three additional checks](audit_output.txt). The [second implementation](audit_transform.py) shares the multiplier table and analytic inequalities. It uses the full momentum grid, complex mixed-radix fixed-point Fourier transforms, 20 terms of the geometric series and direct Bernstein multiplication. It independently checks $L=40$, $L=52$ and the $B=384$ transfer for $L\ge768$. A second audit of all sizes is described below. The programs check finite arithmetic. The operator identities and analytic grid transfer are proved in the text.

Run `python -I -B audit_all.py --jobs 5` for the [complete grid audit](audit_all.py) and compare with [its output](audit_all_output.txt). It reads the target, the rational $F$ and the claimed lower margin for each finite case from the primary output, checks the grid and target lists, and tests each claim independently. The tail claim is specified in the audit itself. It reuses the second implementation's full energy enumeration and Bernstein products. It computes new bounds on the Fourier coefficients with 20 geometric terms and two integer scales. Both orders of the coordinates are evaluated separately. The table of multipliers and the mathematical inequalities are common to the calculations.

For this audit the cosine scale is $C=2^{26}$. Rounding the second implementation's cosines from scale $16C$ to the nearest unit at scale $C$ costs at most $5/(8C)$ including the original error. The data scale is $P=2^{25}$. The two rounded normalized passes have absolute row sums at most one before division rounding. On the already rounded input of amplitude at most $3P$, the total error including the initial floor and rounding to nearest in each pass is at most $1+2(3P\cdot5/(8C)+1/2)<6$ scaled units. The integer range checks allow $4BPC$ for each dot product including the rounding offset and $32\cdot20 P^2$ for the products. The independent control values exceed the recorded margin floors by one or two units of $10^{-15}$ on all 187 finite grids and by two units in the tail.
