# PC-6405 · Uniform local probabilities and a controlled variance correction in folded XXZ

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6405) · [Earlier contribution #7511 by Yixiong Chen](https://github.com/OpenRSI-Foundation/physics-commons/issues/7511)

## Result and scope

Use the **folded Hamiltonian**, infinite temperature, zero magnetization, exchange unit $J=1$ and the integer one-bond two-measurement current of [Ishiyama, Kurose, Fujimoto and Sasamoto](https://arxiv.org/html/2609.37512v2) (IKFS), §§2–3. The strong-anisotropy limit comes first. Write $c=3/(16\pi)$. Then

$$
\begin{aligned}
\Pr(Q_t=0)&=
\frac{\sqrt3}{2 c^{1/4}\Gamma(3/4)}t^{-1/4}
-\frac{13}{6\sqrt3}t^{-1/2}
+\frac{7\sqrt3}{32c^{3/4}\Gamma(1/4)}t^{-3/4}
+O(t^{-1}),\\
\operatorname{Var} Q_t&=\frac{\sqrt t}{\pi\sqrt3}
-\frac{\sqrt3}{8\sqrt t}
+O\big(t^{-1}(1+\log t)^C\big)
\end{aligned}
$$

for some fixed finite $C$. The three peak coefficients are $1.429828622$, $-1.250925583$, $0.865444186$. For **every fixed nonzero integer** $j$, replace $-13/12$ by $-3|j|$ in the second coefficient written as $(2/\sqrt3)(-13/12)$, and $7/16$ by $7/16+3j^2/2$ in the third coefficient written as $\sqrt3(7/16)/(2c^{3/4}\Gamma(1/4))$. In particular the nearest-bin drop is $23t^{-1/2}/(6\sqrt3)+O(t^{-3/4})$.

There is also a local expansion **uniform in all integers** $j$. Put $a=|j|t^{-1/4}$ and

$$
\mathcal I[f]=\int_{1-i\infty}^{1+i\infty}e^{c u^2}f(u)\frac{du}{2\pi i}
$$

with principal powers. Then

$$
\begin{aligned}
\Pr(Q_t=j)
={}&t^{-1/4}\mathcal I\!\left[\sqrt3\,u^{-1/2}e^{-\sqrt3 a\sqrt u}\right]
-\mathbf1_{j=0}\frac{13}{6\sqrt3}t^{-1/2}\\
&+t^{-3/4}\mathcal I\!\left[\sqrt3\,u^{-1/2}e^{-\sqrt3 a\sqrt u}
\left(\frac7{16}u-\frac{7\sqrt3}{48}a u^{3/2}\right)\right]
+O(t^{-1}).
\end{aligned}
$$

The error here is absolute. The leading term is the IKFS M-Wright density times the lattice spacing in rescaled units. Indeed the Laplace transform in $u$ of $e^{-3a^2/(4v)}/\sqrt{\pi v}$ for $v>0$ is $u^{-1/2}e^{-\sqrt3 a\sqrt u}$. Performing the Gaussian contour integral and setting $v=3y/4$ gives $\sqrt{3/\pi}\int_0^\infty y^{-1/2}e^{-3\pi y^2/4-a^2/y}dy$ for the density.

IKFS obtain the limiting law. [Chen's analysis](https://github.com/Schuture/physics-commons-solutions/blob/f57f2288ec0c67cd55fb6f2c7c6b65971494f191/swarm/PC-006405/solution.md), §§2.4–2.5 and 4, gives the same variance coefficient subject to an asymptotic remainder issue and estimates the peak's second coefficient numerically. Here an exact resummation gives the closed coefficient, the next term and the local law. The variance proof controls the oscillatory term and the determinant error to a precision sufficient for the stated coefficient. It leaves Chen's stronger proposed remainder and the kurtosis remainder undecided.

Section 5 transfers these coefficients to the original XXZ Hamiltonian in joint limits with growing finite $\Delta$. At fixed finite $\Delta$, the individual string screening and long-time corrections remain open.

## 1. Charge contour and tail control

Take IKFS (3.1)–(3.10) and (C.40)–(C.43) as input. Use $z=i\theta$, $m=n-k$, $\epsilon'=(\epsilon+k)\bmod 2$, $d=\epsilon+\epsilon'$, $x=(k-d)/2$. The spin variable before symmetrization is

$$
q=A-\frac{k}{2}+\frac{(-1)^m(1-\epsilon')-(1-\epsilon)}2 .
$$

One can include $n=0$ and $\epsilon=1,k=0$ in differences from mass or moments, assigning the latter a formal weight even at $x=-1$, because $q=0$ for those added terms. The weight for the charge integral is $e^{-nz}T^d F_x$, with

$$
F_x=g^x\det(1+\omega K_x),\quad g=(1+3e^z)/4,\quad
\omega=3(e^z+e^{-z}-2)/16,\quad
T f_x=\frac{(3e^z-1)f_x-2f_{x+1}}{3(e^z-1)} .
$$

Here $K_x$ is the restriction to $j,k>x$ of the projection $K(j,k)=\sum_{\ell\ge0}J_{j+\ell}(t)J_{k+\ell}(t)$ on the integer line. Use these charge formulas only at actual $x\ge0$. Removable singularities follow from $F_x=1+3xz/4+O(z^2)$ and the first two differences. Shift each contour to $\Re z=h=t^{-1/2}$. Periodicity cancels the horizontal boundaries. Shift separately at each $n$. The $e^{-nh/2}$ bound below then gives absolute convergence even with the second-moment weight and permits rearrangement on the shifted line.

In estimates write $O_*(t^\alpha)$ for $O(t^\alpha(1+\log t)^C)$ with a finite exponent that may change. Both $n>\sqrt t\log^2 t$ and $|\Im z|> h\log t$ can be discarded with errors smaller than any inverse power. Here are details.

* $\operatorname{Tr}K_0=\sum_{j\ge1}jJ_j^2=t^2(J_0^2+J_1^2)/2-tJ_0J_1/2=t/\pi+O(t^{-1})$ by the Bessel recurrence and the first two stationary-phase terms. The trace drops by at most one per step in $x$.
* For $0\le\lambda\le1$, $\log|1+\lambda\omega|\le C\lambda h^2-c_1\lambda\sin^2(\Im z/2)$ with $c_1>0$. At $h=0$ this follows directly, and the modulus squared changes by $O(\lambda h^2)$ uniformly. Also $|g|\le e^h$, $x\le n/2$ and the coefficients of $T^d$ are $O(t)$. Thus $e^{-nh/2}$ controls the first tail, and in the retained range $\operatorname{Tr}K_{x+i}\gtrsim t$ for $0\le i\le2$ controls the second.
* The total spin mass at fixed $n,\epsilon$ is at most one, and the weighted second moment is $O(n+1)$. To see the latter, read a word of $n$ letters with independent probabilities $2/3$ to add a signed half unit and $1/3$ to flip the sign, initially positive. The number of positive additions is $A$. Counting runs gives exactly (3.6). Two additions at distance $l\ge1$ have product expectation $(2/3)^2(1/3)^{l-1}/4$. Endpoint offsets are bounded. This argument also bounds absolute errors in the variance integral.

## 2. Determinant estimates to the required order

On this central window put $G=e^{3z/4}$, $\nabla f_x=f_{x+1}-f_x$ and $f_x=F_x e^{-ctz^2}G^{-x}$. We use

$$
\begin{aligned}
 f_x&=1+Btz^4+D x z^3+E x^2 z^2/t+O_*(t^{-3/2}),\\
 \nabla f_x&=D z^3+2E xz^2/t+O_*(t^{-2}),\\
 \nabla^2 f_x&=2E z^2/t+
 \frac{3z^2}{16\pi t}(-1)^{x+1}\sin(2t+(x+1)^2/t)+O_*(t^{-5/2}),\\
 B&=-1/(512\pi),\qquad D=-1/64,\qquad E=3/(32\pi).
\end{aligned}
$$

The moving phase in this formula matters on the scale $x\asymp\sqrt t$.

**Trace.** Write $R_x=\operatorname{Tr}K_x$. Then $\nabla R_x=-1/2+J_0^2/2+\sum_{j=1}^x J_j^2$ and $\nabla^2R_x=J_{x+1}^2$. Uniformly for $|j|=O(\sqrt t\log^2 t)$,

$$
 J_j^2=\frac{1+(-1)^j\sin(2t+j^2/t)}{\pi t}+O_*(t^{-2}).
$$

Indeed stationary phase in the integral of $\exp(i(t\sin v-jv))$ gives the cosine with amplitude $\sqrt{2/\pi}(t^2-j^2)^{-1/4}$, phase $\sqrt{t^2-j^2}-j\arccos(j/t)-\pi/4$ and absolute error $O(t^{-3/2})$ uniformly for $|j|/t\le1/2$. The stationary points remain separated with second derivatives bounded away from zero in the rescaled phase. Taylor expansion gives the displayed square. Pairing consecutive terms of the alternating part bounds its partial sums before the $1/(\pi t)$ factor by $O(1+x^2/t)$. Consequently

$$
 \nabla R_x=-1/2+x/(\pi t)+O_*(t^{-1}),\qquad
 R_x=t/\pi-x/2+x^2/(2\pi t)+O_*(t^{-1/2}).
$$

**Quadratic trace defect.** Let $U_x=\operatorname{Tr}(K_x-K_x^2)=\sum_{j>x,k\le x}K(j,k)^2$. In this window $U_x=O(\log t)$ and $\nabla U_x=O_*(t^{-1/2})$. For separation $l\le t/4$, the crossing entries have magnitude $\le C/l$ by (C.41) and the bulk Bessel bound. There are $l$ entries for each such separation. Beyond $t/4$ the total is bounded using (C.41) and $\sum_j J_j^2=1$. For the difference, with $j=x+1$, compare $\sum_{l\ge1}K(j,j+l)^2$ to $\sum_{l\ge1}K(j,j-l)^2$. Each tail beyond $\sqrt t$ is $O(t^{-1/2})$ by the same estimates with one index fixed. Below $\sqrt t$, insertion of the cosine expansion in (C.41) gives

$$
 K(j,j\pm l)^2=\frac{\sin^2(\pi l/2)}{\pi^2 l^2}
 +O\left(\frac{(1+\log t)^C}{l\sqrt t}\right).
$$

In detail, adjacent phases differ by $-\pi/2+O_*(t^{-1/2})$ and phases $l$ apart by $\mp l\pi/2+O_*(l t^{-1/2})$. The numerator after the $t/2$ factor is therefore a signed $\sin(\pi l/2)/\pi$ up to $O_*(l t^{-1/2})$. Summing the difference proves the bound, also sufficient for $\nabla^2 U_x$.

**Logarithm.** In $\log f_x$ the determinant contributes

$$
 (\omega-\omega^2/2)R_x+\omega^2 U_x/2+O_*(t^{-2}).
$$

The first and second differences of the last remainder are $O_*(t^{-3})$, since compression by one site changes each power trace by at most one by interlacing. Now $\omega-\omega^2/2=3z^2/16-z^4/512+O(z^6)$ and $\log g=3z/4+3z^2/32-z^3/64+O(z^4)$. The $xz^2$ terms cancel. Applying the trace estimates before exponentiating proves all three expansions, since $(\nabla\log f_x)^2=O_*(t^{-3})$.

Conjugating $T$ by $G^x$ gives $p+q_1\nabla$ with

$$
 p=\frac{3e^z-1-2G}{3(e^z-1)}=\frac12+\frac z{16}+\frac{z^2}{192}+O(z^3),
 \qquad q_1=\frac{-2G}{3(e^z-1)} .
$$

For probabilities, replacing $(p+q_1\nabla)^df_x$ by $p^d$ costs $O(t^{-1})$ uniformly in the bin. Indeed the retained terms discarded are bounded by $Ct^{-1}$ times a polynomial in $nh$ and $|z|/h$ using $|z|\ge h$. The errors are $O_*(t^{-3/2})$. The weight $e^{-nh/2}$ and Gaussian in $\Im z/h$ integrate these bounds with the $n$-sum. In polynomial approximations the $n$-sum may be re-extended to infinity by the same exponential bound.

## 3. Exact spin resummation and local law

Set

$$
 r=\tfrac23 e^{-5z/8},\quad b=\tfrac13e^{-z},\quad w=p e^{-3z/8},
 \quad A_0=1+r^2-b^2,\quad R=\sqrt{A_0^2-4r^2},\quad L=(A_0-R)/(2r).
$$

Use the branch positive on $z>0$ near zero. The weight $e^{-nz}G^x p^d$ including letter probabilities is $r^k b^m w^d$. Introduce $y$ marking twice the unsymmetrized spin. For a prescribed parity of $m$, the word series without endpoint corrections is $(1-r/y)/(A_0-r(y+y^{-1}))$ for even parity and $b/(A_0-r(y+y^{-1}))$ for odd parity. This is the first row of the inverse of the two-state matrix with diagonal $1-ry,1-r/y$ and off-diagonal $-b$. Summing the four endpoint pairs with their spin offsets gives

$$
 H(y)=\frac{(1+w^2+w(y+y^{-1}))(1-r/y)+b(w+y^{-1})^2}
 {A_0-r(y+y^{-1})}.
$$

The allowed parity of $k$ is enforced by taking even powers of $y$, since twice the spin has parity $k+d$. Total allowed mass is

$$
 M=\tfrac12(H(1)+H(-1))=\frac{(1+w)^2}{2(1-r-b)}
 +\frac{(1-w)^2}{2(1+r-b)} .
$$

The denominator inverse has coefficient $L^{|l|}/R$ at $y^l$, valid since $|r|+|b|<1$ and $|L|<1$. Write

$$
 N(J,K)=(1+w^2)(1-rJ)+w(2J-r(1+K))+b(K+2wJ+w^2).
$$

For the central bin the integrand after removing $e^{ctz^2}$ is $\frac43(N(L,L^2)/R-M)$, with the original additive 1 outside. For $j\ne0$ the symmetrized coefficient is $\frac43 L^{2|j|}N(J,2J^2-1)/R$ with $J=A_0/(2r)$, because the numerator has powers between $-2$ and 1. Expansion gives

$$
\begin{aligned}
 \tfrac43(N(L,L^2)/R-M)&=-2/z+\sqrt3 z^{-1/2}-13/12+(7\sqrt3/16)z^{1/2}+O(z),\\
 \tfrac43 N(J,2J^2-1)/R&=\sqrt3 z^{-1/2}(1+7z/16+O(z^2)),\\
 \log L&=-(\sqrt3/2)\sqrt z-(7\sqrt3/96)z^{3/2}+O(z^{5/2}).
\end{aligned}
$$

Rescale $z=hu$. Uniformity in $j$ follows from $\Re\sqrt z\ge\sqrt{|z|/2}$, since powers of $|j|\sqrt{|z|}$ from the exponential remainder are absorbed by $\exp(-c_2|j|\sqrt{|z|})$ for some $c_2>0$. The complementary Gaussian tail allows extension of the rescaled integrals to infinity. Finally

$$
 \mathcal I[u^\nu]=\frac{c^{-(1+\nu)/2}}{2\Gamma((1-\nu)/2)}
$$

by moving to the imaginary axis for $\Re\nu>-1$ and analytic continuation. The pole $-2/z$ cancels the outside 1. These steps give the three stated local formulas.

## 4. Controlling the variance

For the second moment use the same projected generating function. Denote its second spin derivative including the $4/3$ by

$$
 V=\tfrac23\left[(y\partial_y/2)^2 H(y)\big|_{y=1}
 +(y\partial_y/2)^2 H(y)\big|_{y=-1}\right]
 =\frac{4}{3z^2}-\frac7{36}+O(z).
$$

The expansion uses the exact $p$. The multipliers for $x$ and $d$ before specializing variables are $X=(r\partial_r-w\partial_w)/2$ and $Y=w\partial_w$. At the leading pole $V$ is proportional to $(1+w)^2(1-r-b)^{-2}$ with smooth nonzero remaining factor independent of $w$ at the pole. Thus

$$
 \frac{XV}{V}\sim\frac8{9z},\quad
 \frac{X^2 V}{V}\sim\frac{32}{27z^2},\quad
 \frac{YV}{V}\sim\frac23,\quad
 \frac{XYV}{XV}\sim\frac23,\quad
 \frac{(Y^2-Y)V}{2V}\sim\frac19 .
$$

All errors here are relative $O(z)$. In $(p+q_1\nabla)^df_x/p^d$ the multiplier $q_1/p=-4/(3z)+O(1)$. After the sum the smooth $D$ and $E$ corrections relative to the leading pole, at the order needed, are

$$
 D z^2\left(\frac89-\frac43\frac23\right),\qquad
 \frac E t\left(\frac{32}{27}-\frac83\frac23\frac89+\frac{32}9\frac19\right).
$$

Both vanish. The last term includes the double difference for $d=2$. The errors from the three determinant estimates cost $O_*(t^{-1})$ after integrating and summing by the second-moment bound of §1.

**Oscillatory double difference.** Only $d=2$ contributes, hence $k=2x+2$. After summing over $m$, its weight without the oscillatory sine or $O(1/t)$ prefactor is a sum of terms

$$
 (\alpha_\pm(z) k+\beta_\pm(z))\left(\frac r{1\pm b}\right)^k
$$

with bounded analytic coefficients near zero. Indeed take the coefficient of $w^2$ in $(y\partial_y/2)^2H|_{y=1}$ as a rational function of $r$ at fixed $b$, extract degree $k$ and multiply back by $r^k w^2$. Only simple and double poles at $1\pm b$ occur, with a proper rational function. Restriction to even $k$ enforces the parity. The fast geometric term sums absolutely to $O(1)$. For the slow one $|r/(1-b)|\le e^{-5h/8}$ and $(r/(1-b))^2=1+O(z)$. Pair successive $x$ in the alternating sum. Changes of the affine weight are bounded, geometric changes cost $O(|z|)$ relatively, and sine changes are at most $(2x+3)/t$. Hence the paired sum is $O_*(\sqrt t)$ by the geometric moments. With the prefactor $O(1/t)$ and contour width $O_*(t^{-1/2})$ the contribution is $O_*(t^{-1})$.

It remains to integrate $4/(3z^2)-7/36+(4/3)Bt z^2$ with the Gaussian. Since $\mathcal I[u^2]/\mathcal I[1]=-1/(2c)$, the effective constant is $-7/36+1/144=-3/16$. Using $\mathcal I[u^{-2}]=\sqrt{c/\pi}$ gives the variance as claimed.

## 5. A joint finite-anisotropy regime for the original Hamiltonian

The folded result implies a statement about the **original quantum chain** along large but finite anisotropies. Write $P_\Delta,V_\Delta$ for the bin probabilities and variance there, $P_F,V_F$ for folded dynamics. For $t\ge1$ and $\Delta>1$ there are constants independent of both such that

$$
 \begin{aligned}
 \sup_j|P_\Delta(j)-P_F(j)|&\le C\left(t^{11/8}/\Delta+t^3/\Delta^2+e^{-c_3t}\right),\\
 |V_\Delta-V_F|&\le C\left(t^{9/4}/\Delta+t^4/\Delta^2+e^{-c_3t}\right).
 \end{aligned}
$$

In particular the three displayed probability orders persist with error $o(t^{-3/4})$ if $\Delta/t^{17/8}\to\infty$, and the variance coefficient persists with error $o(t^{-1/2})$ if $\Delta/t^{11/4}\to\infty$. For the first two probability orders alone, $\Delta/t^{15/8}\to\infty$ suffices. These are sufficient conditions. The powers are not claimed optimal.

**Proof.** Go to the interaction picture of $\Delta\sum_i S_i^z S_{i+1}^z$, which commutes with the measurement. A swap of opposite neighbors changes the Ising energy in the bulk by $0$ or $\pm\Delta$ according as their exterior neighbors are equal or opposite. The new Hamiltonian $H(s)$ consists of four-site terms of bounded norm with frequencies $0,\pm\Delta$. Its zero-frequency part $H_F$ is exactly the folded Hamiltonian, up to an immaterial hopping sign changed by a staggered $z$ rotation. All bounds below use the normalized infinite-temperature trace.

Restrict the time-dependent interaction to terms supported in a box of radius $R=\lceil C_0t\rceil$ about the junction. For sufficiently large fixed $C_0$, the errors in individual probabilities and in variance are exponentially small uniformly in $\Delta$. To detail this reduction, in a larger box let $S$ be the left half magnetization, $U$ the interaction-picture propagator and $U_\lambda=e^{i\lambda S}U e^{-i\lambda S}$ for real $\lambda$. The characteristic function is the trace of $U^\dagger U_\lambda$. Its unitary evolution has generator $U^\dagger(e^{i\lambda S}H(s)e^{-i\lambda S}-H(s))U$. The operator in parentheses is supported at the cut and uniformly bounded. The analogous integrand for $U^\dagger S U-S$ is $U^\dagger i[H(s),S]U$, also localized before evolution. By the time-dependent Lieb–Robinson bound ([Nachtergaele, Sims and Young, Theorem 3.1](https://arxiv.org/pdf/1810.02428#page=20)), removing the finitely many interactions crossing the box edges changes either evolved local operator by at most $Ct e^{v t-\mu R}$ in operator norm. This follows by integrating the commutators with those edge terms in Duhamel's formula. The constants depend only on interaction range and strength. Integrating once more for the two unitaries and the spin change gives the assertion by Fourier inversion and by taking the trace of the squared spin change, whose factors have norm $O(t)$. Polynomial factors are absorbed into a smaller exponential rate. The same comparison holds for folded dynamics. This argument also justifies taking the exterior volume to infinity.

In the radius-$R$ box denote normalized Schatten norms by $\|\cdot\|_p$. Interpolate $H_\alpha=H_F+\alpha(H-H_F)$, $0\le\alpha\le1$, with propagator $U_\alpha$. The primitive $B(s)=\int_0^s(H(v)-H_F)dv$ is a sum of traceless local terms of norm $O(1/\Delta)$. So is $[H_\alpha(s),B(s)]$, since disjoint commutators vanish. Both sums have normalized fourth norm $O(\sqrt R/\Delta)$. In the trace expansion of the fourth power of the norm, a term with any isolated support vanishes by factorization and tracelessness. The remaining quadruples have at most two connected components of overlapping supports and thus $O(R^2)$ choices. This argument also gives $\|S\|_4=O(\sqrt R)$.

The identity

$$
 U_\alpha(t)^\dagger\partial_\alpha U_\alpha(t)
 =-i\int_0^t U_\alpha(s)^\dagger B'(s)U_\alpha(s)\,ds
$$

and integration by parts give a boundary $B(t)$ conjugated by a unitary and an integral of conjugated commutators. Hence $\|U_1-U_0\|_4\le C(1+t)\sqrt R/\Delta$. The bound also holds in second norm. Orthogonal projection of the matrix entries onto pairs whose left magnetization differs by $j$ has squared normalized second norm $P(j)$ on either propagator. Consequently $|\sqrt{P_1(j)}-\sqrt{P_0(j)}|\le Ct^{3/2}/\Delta$ in the box. The folded local law and the exponential comparison give $\sup_j\sqrt{P_0(j)}=O(t^{-1/8})$ there. Squaring the estimate proves the probability bound.

Finally the mean vanishes by the trace, and $\sqrt{V_\alpha}=\|[S,U_\alpha]\|_2$ at both endpoints. Hölder's inequality bounds their difference by $2\|S\|_4\|U_1-U_0\|_4\le Ct^2/\Delta$. In the box $\sqrt{V_0}=O(t^{1/4})$ by the folded result. Squaring and restoring the exponentially small comparison proves the second estimate.

## Checks and context

Run `python -B -I -X utf8 check.py` in this folder. The standard-library script uses $z=3u^2$ to check the series by rational arithmetic, verifies both cancellations, enumerates all words through length ten against IKFS (3.6), and checks the Ising energy changes of all allowed four-site swaps. See [output](check_output.txt) and [research notes](log.md). These checks concern the algebra. The contour, projection and locality bounds are analytic.

The small-count origin of a relative $t^{-1/4}$ peak correction in the related $t$–$0$ model is discussed by [Fujimoto et al., Supplemental Material §VI](https://arxiv.org/abs/2602.24008). The endpoint factors in this calculation are specific to the folded physical current. The [soliton-gas theory](https://arxiv.org/abs/2611.33274) provides a separate description of finite-time rounding. No choice of its phenomenological screening parameters is assumed here.
