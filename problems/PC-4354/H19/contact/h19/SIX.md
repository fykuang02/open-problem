# A six-field lower bound at every filling

For the energy and spin conventions of [the main note](README.md), the following affine lower bound is independent of the external energy certificates.

$$
e(n)\ge \alpha+\beta n,\qquad
\alpha=-\frac{756183842171}{921600000000},\qquad
\beta=-\frac{4875302361023}{7372800000000}.
\tag{1}
$$

Its main use here is near density 0.5081. The slope differs substantially from that of the H13 lower bound. The two lines will restrict opposite ends of an affine segment of the energy curve.

## 1. Occupied and unoccupied Gram matrices

At mean density $n$ take periodic minimizing states and average over translations, spin exchange, square symmetries and complex conjugation in the occupation basis. Write $E$ for the energy per site, $p=n/2$, $c_i=c_{i\uparrow}$, $d_i=n_{i\downarrow}$ and label the four signed unit directions $\delta=+x,-x,+y,-y$. The six fields at site $i$ are $P_{i,a} c_i$ with masks
$$
 P_{i,0}=1-d_i,\quad P_{i,1}=d_i,\qquad P_{i,\delta}=d_{i+\delta}.
$$
All masks commute with each other and with all up fields. Use their unitary Fourier transforms $u_{ka}$ with phase $e^{-ik\cdot i}$. Put $M_{ab}(k)=\langle u_{ka}^\dagger u_{kb}\rangle$. CAR and positivity of both orderings imply
$$
 0\preceq M(k)\preceq D,\qquad D_{ab}=\langle P_{0,a}P_{0,b}\rangle .
$$
Indeed the Gram matrix of the opposite ordering enters transposed, which preserves positivity. For the mean over all torus momenta,
$$
 \operatorname{av}_k e^{ik\cdot z}M_{ab}(k)=
 \langle c_0^\dagger P_{0,a}P_{z,b}c_z\rangle .
\tag{2}
$$
Denote the expectations of $d_i d_j$ for displacements $(1,0),(2,0),(1,1)$ by $R_1,R_2,R_d$, respectively. Each lies in $[0,p]$. The upper left two-by-two block of $D$ is $\mathrm{diag}(1-p,p)$. Its remaining entries are
$$
 D_{0,\delta}=p-R_1,\quad D_{1,\delta}=R_1,\quad
 D_{\delta,\delta}=p,\quad D_{\delta,-\delta}=R_2,\quad
 D_{\delta,\eta}=R_d\ \ (\eta\perp\delta).
$$

Let $D_o=\langle n_{0\uparrow}d_0\rangle$,
$A=\langle n_{0\uparrow}(1-d_0)d_\delta\rangle$,
$B_1=\langle n_{0\uparrow}d_0d_\delta\rangle$, and
$X=\langle c_0^\dagger(1-d_0)(1-d_\delta)c_\delta\rangle$.
The edge hop in $X$ is a partial isometry between a singly up and an empty site in opposite orientations. Its initial and final projections have equal expectation by symmetry. Cauchy–Schwarz therefore gives
$$
 X\le \langle n_{0\uparrow}(1-d_0)(1-n_{\delta\uparrow})(1-d_\delta)\rangle
 = p-D_o-A-R_1+2B_1-\langle n_{0\uparrow}d_0 n_{\delta\uparrow}d_\delta\rangle .
$$
In the expansion the two terms with three number operators equal $B_1$ by spin exchange and bond reflection. In particular
$$
 D_o+X+A-2B_1\le p-R_1 .
\tag{3}
$$

## 2. A Hermitian symbol

Use the nine exact parameters
$$
 (\ell,b,h,r,s,t,w,f,g)=
 10^{-5}(-200494,153042,14208,48637,-96717,450,24349,27793,27544).
$$
Here $t$ denotes a multiplier only. With $z_\delta=e^{ik\cdot\delta}$, let $e_k=-2\sum_\delta z_\delta=-4(\cos k_x+\cos k_y)$ and $(v_0,v_1)=(r,s)$. Define $K$ by Hermitian completion of the following entries, where $k_\perp$ is the coordinate perpendicular to $\delta$.
$$
\begin{aligned}
 K_{00}&=(1-w/8)e_k-\ell,& K_{01}&=(1+s/2)e_k+b,\\
 K_{11}&=(1+s+t/2)e_k-\ell+8+w,\\
 K_{a,\delta}&=-h+(1-3a)w/8+v_a z_\delta-\tfrac f2 z_\delta^2-g z_\delta\cos k_\perp
 \qquad (a=0,1),\\
 K_{\delta,\delta}&=2h,& K_{\delta,-\delta}&=t\bar z_\delta+f\bar z_\delta^2,\\
 K_{\delta,\eta}&=g z_\eta\bar z_\delta\qquad (\eta\perp\delta).
\end{aligned}
$$
The identity used in the proof is
$$
 \operatorname{av}_k\mathrm{tr}(KM)=E-\ell p+w(D_o+X+A-2B_1).
\tag{4}
$$

To verify (4), the bare kinetic coefficient $e_k$ acts on $M_{00}+M_{01}+M_{10}+M_{11}$. Spin exchange accounts for the factor of two. The means of $M_{00}+M_{11},M_{11},M_{01}$ are $p,D_o,0$. The means of $M_{0,\delta},M_{1,\delta},M_{\delta,\delta}$ are $A,B_1,A+B_1$, which cancel the terms with $h$. The four terms from $-w e_k M_{00}/8$ each contribute $wX/4$. The other cancellations follow from (2). Under the indicated phase and momentum average one has the following replacements.

| Phase | Entry | Replacement |
|---|---|---|
| $\bar z_\delta$ | $M_{0,\delta}$ | $0$ |
| $\bar z_\delta$ | $M_{1,\delta}$ | $M_{1,0}+M_{1,1}$ |
| $\bar z_\delta$ | $M_{-\delta,\delta}$ | $M_{11}$ |
| $z_\eta\bar z_\delta$, $\eta\ne\delta$ | $M_{\eta,\delta}$ | $M_{0,\delta}+M_{1,\delta}$ |

For example the last line puts both masks at site $\eta$, so $d_\eta^2=d_\eta$. Summing that line over ordered directions and taking real parts gives the cancellations with $f,g$. The [word checker](words.py) independently expands the entire identity into integer coefficients of $c_0^\dagger(\prod_{x\in S}d_x)c_z$, with directional averages taken on the right of (4).

Since $w>0$, (3) and (4) give
$$
 E\ge(\ell-w)p+wR_1+\operatorname{av}_k\mathrm{tr}(KM).
\tag{5}
$$

## 3. Real coordinates and the continuous certificate

Let $S=\mathrm{diag}(I_2,T,T)$ with columns $(1,1)^T,(-i,i)^T$ in $T$. Put $K'=S^\dagger KS$ and apply $M'=S^{-1}MS^{-\dagger}$, $D'=S^{-1}DS^{-\dagger}$. The trace pairing is unchanged. The new labels are $0,1,C_x,S_x,C_y,S_y$. The first block of $D'$ is unchanged. Its other nonzero entries up to symmetry are
$$
 D'_{0,C_i}=p-R_1,\quad D'_{1,C_i}=R_1,\quad
 D'_{C_i,C_i}=(p+R_2)/2,\quad D'_{S_i,S_i}=(p-R_2)/2,\quad D'_{C_x,C_y}=R_d .
$$
If $Y(k)\succeq0$ and $K'(k)+Y(k)\succeq0$, then $\mathrm{tr}(KM)\ge-\mathrm{tr}(YD')$. Indeed $\mathrm{tr}(KM)+\mathrm{tr}(YD')=\mathrm{tr}((K'+Y)M')+\mathrm{tr}(Y(D'-M'))$, and each term on the right is nonnegative.

To obtain both inequalities on the **whole** momentum torus take $N=96$, $\theta_j=\pi j/N$ for $0\le j<2N$,
$$
 a_l=((N-1)^2-l^2)_+,\qquad b_d=\sum_l a_l a_{l+d},\qquad
 P_j(x)=\frac{|\sum_l a_l e^{il(x-\theta_j)}|^2}{2N b_0}.
$$
The squared modulus has degree $2N-4$. Thus for $|d|\le2$ there is no aliasing and
$$
 \sum_j P_j(x)e^{id\theta_j}=(b_d/b_0)e^{idx}.
$$
Each $P_j$ has normalized integral $1/(2N)$, the weights are nonnegative and sum to one. Multiply every Fourier coefficient at $(d_1,d_2)$ of $K'$ by $b_0^2/(b_{d_1}b_{d_2})$ to form $K^\sharp$. Both degrees are at most two. Tensor interpolation of the samples of $K^\sharp$ by $P_i P_j$ returns $K'$ exactly. Interpolating the certified matrices $Y_{ij}$ by these same weights gives a feasible $Y$ whenever $Y_{ij}$ and $K^\sharp(\theta_i,\theta_j)+Y_{ij}$ are positive semidefinite. The normalized integral of $Y$ is the simple grid mean.

For clarity, write $c_i,s_i,C'_i,S'_i$ for $\cos k_i,\sin k_i,\cos(2k_i),\sin(2k_i)$ after multiplying the first two by $b_0/b_1$ and the last two by $b_0/b_2$. In $K^\sharp$ the first block above uses $e_k=-4(c_x+c_y)$. For $j\ne i$ the other entries are
$$
\begin{aligned}
 K^\sharp_{a,C_i}&=-2h+(1-3a)w/4+2v_a c_i-f C'_i-2g c_i c_j,\\
 K^\sharp_{a,S_i}&=2v_a s_i-f S'_i-2g s_i c_j .
\end{aligned}
$$
The same-axis block has diagonal $4h\pm(2t c_i+2f C'_i)$ and off-diagonal $2t s_i+2f S'_i$. The $x,y$ block is $4g(c_x,s_x)^T(c_y,s_y)$. Reflection changes the corresponding sine sign, and exchanging axes swaps the last two pairs of labels. These orthogonal transformations preserve $D'$. Choose one transformed witness for each grid point from the triangle $0\le j\le i\le96$. At symmetry stabilizers any such choice works.

## 4. Integer tests and errors

[cones.gz](cones.gz) stores 4,753 upper triangles in increasing $i$, then increasing $j$. Each is 21 signed little-endian int32 values in row order, giving $Z=10^8Y_{ij}$. The [main checker](verify.py) verifies positive definiteness of the integer matrices
$$
 Z,\qquad Z+\lfloor 10^8\widetilde K^\sharp\rfloor-7I
$$
using fraction-free elimination with exact division checks. Here $\widetilde K^\sharp$ uses rational approximations to the four scaled trigonometric values at each node and flooring is entrywise.

Machin's identity and alternating sums give a lower value of $\pi$ with error below $10^{-25}$. Arguments up to $2\pi$ have error at most $2\cdot10^{-25}$. Taylor through degree 52 contributes less than $7^{53}/53!<10^{-23}$. Scaling by $b_0/b_d<2$ and flooring at $10^{18}$ leaves error below $2\cdot10^{-18}$ in each input. Each exact and approximate input has modulus at most two. In the displayed real formulas the sum of absolute variable coefficients per entry is below 100 and products of two inputs have error below $8\cdot10^{-18}$. Hence the entry error before scaling is below $10^{-14}$. After multiplication by $10^8$ and flooring, the symmetric error has row sums of absolute values below $6(1+10^{-6})<7$. The diagonal reserve is sufficient.

For an independent check, [audit.py](audit.py) starts with $\cos(\pi/3)=1/2$ and takes five half angles with integer square roots at scale $10^{60}$. Each cosine step contracts errors by at least a factor two and adds at most one unit of flooring, so the error is below five units. The sine from the complementary square root is above $1/40$ in the computed interval and the difference-of-squares formula bounds its error by 401 units. The complex powers up to 192 steps add less than $10^{-50}$ in absolute error, using at each step a factor at most $1+406\cdot10^{-60}$ on the previous error and less than $410\cdot10^{-60}$ new error. Scaling and flooring at $10^{23}$ gives a sharper tolerance than in the first check. This verifier builds the original complex symbol with the indicated Fourier rescaling, performs the congruence and computes leading determinants by subset expansion.

Finally the integral trace against $D'$ is affine in $(1,p,R_1,R_2,R_d)$. Taking the periodic limit in (5) gives the integral by continuity, with uniform convergence of this trace sum over the bounded moments since there are only five coefficients. The three remaining coefficients of $R_1,R_2,R_d$ on the right of (5) after subtraction of the trace are
$$
 -984265651/921600000000,\qquad
 140320423/614400000000,\qquad
 4523033047/1843200000000.
$$
Minimize independently on $[0,p]$ and use $p=n/2$ to obtain (1). The second checker evaluates all eight endpoint choices. No feasibility of the unphysical endpoints is assumed.
